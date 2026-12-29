#include "row_ops.hpp"

#ifdef STABAAL_AVX2_DISPATCH

#include <bit>
#include <cstddef>
#include <cstdint>
#include <cstring>

#include "stabaal/detail/bit_ops.hpp"
#include "stabaal/types.hpp"

namespace stabaal::detail::avx2 {

namespace {

constexpr std::size_t kWords{4};
using Block [[gnu::vector_size(kWords * sizeof(BitWord))]] = BitWord;

/**
 * Load four consecutive words without requiring 32-byte alignment.
 * @param src Words containing the block.
 * @param offset Index of the first word to read.
 * @return The four words in storage order.
 */
[[nodiscard, gnu::target("avx2,popcnt")]] Block Load(const ConstBitWordSpan src,
                                                     const std::size_t offset) noexcept {
    Block value;
    std::memcpy(&value, src.subspan(offset, kWords).data(), sizeof value);
    return value;
}

/**
 * Store four consecutive words without requiring 32-byte alignment.
 * @param dst Words receiving the block.
 * @param offset Index of the first word to write.
 * @param value Block to store.
 */
void Store(const BitWordSpan dst, const std::size_t offset, const Block& value) noexcept {
    std::memcpy(dst.subspan(offset, kWords).data(), &value, sizeof value);
}

/**
 * Accumulate the phase exponent modulo four at each bit position across blocks.
 */
struct PhaseSum {
    Block low{};
    Block high{};

    /**
     * Add the phase contributions from a block.
     * @param selected Bits contributing a factor of i.
     * @param negative Bits contributing an additional factor of -1 when selected.
     */
    void Add(const Block& selected, const Block& negative) noexcept {
        high ^= selected & (low ^ negative);  // Carry from low and apply the sign.
        low ^= selected;
    }

    /**
     * Sum the phase contributions across all bit positions.
     * @return Exponent p in [0, 3] for the accumulated phase factor i^p.
     */
    [[nodiscard]] unsigned Value() const noexcept {
        const auto ones{low};
        const auto twos{high};
        PhaseExponent count{0};
        BitWord signs{0};
        for (std::size_t i{0}; i < kWords; ++i) {
            count += std::popcount(ones[i]);
            signs ^= twos[i];
        }

        return ReducePhase(count + PhaseExponent{2} * std::popcount(signs));
    }
};

/**
 * Select the words in the final block that do not overlap an earlier block.
 * For six words, blocks [0..3] and [2..5] overlap, so only words 4 and 5 contribute
 * to the phase in the final block.
 * @param words Number of active words per component, at least four.
 * @return A mask with all bits set in each selected lane and zero elsewhere.
 */
[[nodiscard, gnu::target("avx2,popcnt")]] Block LastLanes(const std::size_t words) noexcept {
    const auto remaining{(words - 1) % kWords + 1};
    using Indices [[gnu::vector_size(sizeof(Block))]] = std::int64_t;
    return Indices{3, 2, 1, 0} < static_cast<std::int64_t>(remaining);
}

/**
 * Four consecutive words from each component of a Pauli string.
 */
struct RowBlock {
    Block x;
    Block z;

    /**
     * Multiply this block by another in place, updating every lane.
     * @param other Right-hand block of the product.
     * @param phase Accumulator for the product's phase, excluding stored signs.
     * @param lanes Mask selecting which lanes contribute to the phase.
     */
    void Multiply(const RowBlock& other, PhaseSum& phase, const Block& lanes = ~Block{}) noexcept {
        const auto new_x{x ^ other.x};
        const auto anticommuting{(x & other.z) ^ (z & other.x)};
        phase.Add(anticommuting & lanes, (new_x & other.z) ^ (x & z));
        x = new_x;
        z ^= other.z;
    }
};

}  // namespace

bool CanUse(const std::size_t words) noexcept {
    return words >= kWords && __builtin_cpu_supports("avx2") && __builtin_cpu_supports("popcnt");
}

[[gnu::target("avx2,popcnt")]] PhaseExponent Multiply(const BitWordSpan xs, BitWord* const zs_data,
                                                      const BitWord* const other_xs_data,
                                                      const BitWord* const other_zs_data) noexcept {
    const BitWordSpan zs{zs_data, xs.size()};
    const ConstBitWordSpan other_xs{other_xs_data, xs.size()};
    const ConstBitWordSpan other_zs{other_zs_data, xs.size()};
    const auto last{xs.size() - kWords};
    PhaseSum phase;

    // Read the last block before any writes so overlapping lanes get the same product.
    RowBlock tail{Load(xs, last), Load(zs, last)};
    tail.Multiply({Load(other_xs, last), Load(other_zs, last)}, phase, LastLanes(xs.size()));
    for (std::size_t i{0}; i < last; i += kWords) {
        RowBlock row{Load(xs, i), Load(zs, i)};
        row.Multiply({Load(other_xs, i), Load(other_zs, i)}, phase);
        Store(xs, i, row.x);
        Store(zs, i, row.z);
    }

    Store(xs, last, tail.x);
    Store(zs, last, tail.z);
    return phase.Value();
}

[[gnu::target("avx2,popcnt")]] void CleanUpAndCollapse(
    BitWord* const first_row, const BitWordSpan signs, const QubitSize num_slots,
    const QubitSize pivot, const ConstBitWordSpan targets, const bool apply_s_dagger,
    const bool pivot_outcome) noexcept {
    const auto stride{signs.size()};
    const auto row_words{2 * stride};
    const BitWordSpan rows{first_row, row_words * num_slots};
    const auto last{targets.size() - kWords};
    const auto tail_targets{Load(targets, last)};
    const auto tail_selected{tail_targets & LastLanes(targets.size())};
    for (QubitSize q{0}; q < num_slots; ++q) {
        const auto row{rows.subspan(q * row_words, row_words)};
        const auto xs{row.first(stride)};
        const auto zs{row.last(stride)};
        const bool x{GetBit(xs, pivot)};
        const bool z{GetBit(zs, pivot)};
        const auto mask{x ? ~BitWord{0} : BitWord{0}};

        // Target Z bits add one. Each X/Z overlap supplies an extra sign.
        PhaseSum phase;
        const auto tail_x{Load(xs, last)};
        phase.Add(Load(zs, last) & tail_selected, tail_x);
        for (std::size_t i{0}; i < last; i += kWords) {
            const auto t{Load(targets, i)};
            const auto old_x{Load(xs, i)};
            phase.Add(Load(zs, i) & t, old_x);
            Store(xs, i, old_x ^ (t & mask));
        }

        Store(xs, last, tail_x ^ (tail_targets & mask));

        const auto value{phase.Value()};
        const bool parity{(value & 1U) != 0};
        const bool negative{(value & 2U) != 0};
        const bool flip =
            UpdatePivot(xs, zs, pivot, x, z, parity, negative, apply_s_dagger, pivot_outcome);
        FlipBit(signs, q, flip);
    }
}

}  // namespace stabaal::detail::avx2

#endif
