#include "stabaal/detail/pauli_string_view.hpp"

#include <algorithm>
#include <bit>
#include <cassert>
#include <cstddef>
#include <optional>
#include <span>

#include "row_ops.hpp"
#include "stabaal/detail/bit_ops.hpp"
#include "stabaal/types.hpp"

namespace stabaal::detail {

namespace {

/**
 * Multiply packed Pauli strings, storing the product's components in xs and zs.
 * @param xs Writable X components of the left-hand string.
 * @param zs Writable Z components of the left-hand string.
 * @param other_xs X components of the right-hand string.
 * @param other_zs Z components of the right-hand string.
 * @return Exponent p in [0, 3] for the product's phase factor i^p, excluding stored signs.
 */
PhaseExponent XorPauliWords(const BitWordSpan xs, const BitWordSpan zs,
                            const ConstBitWordSpan other_xs,
                            const ConstBitWordSpan other_zs) noexcept {
    PhaseExponent exponent{0};
    BitWord negative_phases{0};
    for (std::size_t i{0}; i < xs.size(); ++i) {
        const auto x{xs[i]};
        const auto z{zs[i]};
        const auto other_x{other_xs[i]};
        const auto other_z{other_zs[i]};
        const auto new_x{x ^ other_x};
        const auto new_z{z ^ other_z};
        const auto cross_xz{x & other_z};
        const auto cross_zx{z & other_x};
        const auto anticommuting{cross_xz ^ cross_zx};
        // Anticommuting Paulis contribute i, with another factor of -1 for XZ, ZY, YX.
        exponent += std::popcount(anticommuting);
        negative_phases ^= anticommuting & ((new_x & other_z) ^ (x & z));
        xs[i] = new_x;
        zs[i] = new_z;
    }

    return ReducePhase(exponent + PhaseExponent{2} * std::popcount(negative_phases));
}

}  // namespace

// Packed rows of up to three words use the fixed-size overloads below.
__attribute__((target_clones("popcnt", "default"))) PhaseExponent
XorWordsWithPhase(const BitWordSpan xs, BitWord* const zs, const BitWord* const other_xs,
                  const BitWord* const other_zs) noexcept {
#ifdef STABAAL_AVX2_DISPATCH
    if (avx2::CanUse(xs.size())) return avx2::Multiply(xs, zs, other_xs, other_zs);
#endif
    return XorPauliWords(xs, {zs, xs.size()}, {other_xs, xs.size()}, {other_zs, xs.size()});
}

__attribute__((target_clones("popcnt", "default"))) PhaseExponent XorPackedWithPhase(
    const std::span<BitWord, 2> dst, const std::span<const BitWord, 2> src) noexcept {
    return XorPauliWords(dst.first<1>(), dst.last<1>(), src.first<1>(), src.last<1>());
}

__attribute__((target_clones("popcnt", "default"))) PhaseExponent XorPackedWithPhase(
    const std::span<BitWord, 4> dst, const std::span<const BitWord, 4> src) noexcept {
    return XorPauliWords(dst.first<2>(), dst.last<2>(), src.first<2>(), src.last<2>());
}

__attribute__((target_clones("popcnt", "default"))) PhaseExponent XorPackedWithPhase(
    const std::span<BitWord, 6> dst, const std::span<const BitWord, 6> src) noexcept {
    return XorPauliWords(dst.first<3>(), dst.last<3>(), src.first<3>(), src.last<3>());
}

/**
 * Fill measurement targets and count Y positions in the measured generator.
 * Uses POPCNT when supported, with a default CPU fallback.
 * @param xs_data X components of the measured generator.
 * @param zs_data Z components of the measured generator.
 * @param pivot Bit position with an X component, excluded from the targets.
 * @param targets Output words containing the X-component bits with the pivot bit cleared.
 * @return Number of Y positions, including the pivot if it is Y.
 */
__attribute__((target_clones("popcnt", "default"))) std::size_t MeasurementTargetWords(
    const BitWord* const xs_data, const BitWord* const zs_data, const QubitSize pivot,
    const BitWordSpan targets) noexcept {
    const ConstBitWordSpan xs{xs_data, targets.size()};
    const ConstBitWordSpan zs{zs_data, targets.size()};
    std::size_t y_count{0};
    for (std::size_t i{0}; i < targets.size(); ++i) {
        targets[i] = xs[i];
        y_count += static_cast<std::size_t>(std::popcount(xs[i] & zs[i]));
    }

    SetBit(targets, pivot, false);
    return y_count;
}

namespace {

struct CleanupCounts {
    std::size_t z_count;
    bool overlap_parity;
};

/**
 * Count target Z components and toggle target X components if the pivot has an X component.
 * @param xs_data Writable X components of the generator.
 * @param zs_data Z components of the generator.
 * @param targets Packed bits marking cleanup target positions.
 * @param x X component at the pivot.
 * @return Target Z-component count and the parity of target X/Z overlaps before the update.
 */
CleanupCounts CleanUpWords(BitWord* const xs_data, const BitWord* const zs_data,
                           const ConstBitWordSpan targets, const bool x) noexcept {
    const BitWordSpan xs{xs_data, targets.size()};
    const ConstBitWordSpan zs{zs_data, targets.size()};
    CleanupCounts result{0, false};
    BitWord overlap{0};
    const auto mask{x ? ~BitWord{0} : BitWord{0}};
    for (std::size_t i{0}; i < targets.size(); ++i) {
        const auto selected_z{zs[i] & targets[i]};
        result.z_count += static_cast<std::size_t>(std::popcount(selected_z));
        overlap ^= xs[i] & selected_z;
        xs[i] ^= targets[i] & mask;
    }

    result.overlap_parity = std::popcount(overlap) % 2 != 0;
    return result;
}

}  // namespace

PauliStringView::PauliStringView(const BitWordSpan xs, const BitWordSpan zs) noexcept
    : xs_{xs.data()}, zs_{zs.data()}, num_words_{xs.size()} {
    assert(xs.size() == zs.size());
}

BitWordSpan PauliStringView::XWords() const noexcept { return {xs_, num_words_}; }

BitWordSpan PauliStringView::ZWords() const noexcept { return {zs_, num_words_}; }

bool PauliStringView::AnyX(const QubitSize num_qubits) const noexcept {
    const auto words{XWords().first(WordCount(num_qubits))};
    return std::any_of(words.begin(), words.end(), [](const auto word) { return word != 0; });
}

bool PauliStringView::IsIdentityAt(const QubitSize index) const noexcept {
    const auto word{index / kBitsPerWord};
    const auto present{XWords()[word] | ZWords()[word]};
    return ((present >> (index % kBitsPerWord)) & 1U) == 0;
}

bool PauliStringView::GetX(const QubitSize index) const noexcept { return GetBit(XWords(), index); }

bool PauliStringView::GetZ(const QubitSize index) const noexcept { return GetBit(ZWords(), index); }

void PauliStringView::SetX(const QubitSize index, const bool value) noexcept {
    SetBit(XWords(), index, value);
}

void PauliStringView::SetZ(const QubitSize index, const bool value) noexcept {
    SetBit(ZWords(), index, value);
}

void PauliStringView::SwapXZ(const QubitSize index) noexcept {
    const auto word{index / kBitsPerWord};
    auto& x{XWords()[word]};
    auto& z{ZWords()[word]};
    const auto differing_bit{(x ^ z) & (BitWord{1} << (index % kBitsPerWord))};
    x ^= differing_bit;
    z ^= differing_bit;
}

bool PauliStringView::IsLocalTo(const QubitSize pivot, const QubitSize num_qubits) const noexcept {
    assert(pivot < num_qubits);
    const auto word{pivot / kBitsPerWord};
    const auto xs{XWords().first(WordCount(num_qubits))};
    const auto zs{ZWords().first(xs.size())};
    const auto other_bits{~(BitWord{1} << (pivot % kBitsPerWord))};
    if (((xs[word] | zs[word]) & other_bits) != 0) return false;
    for (std::size_t i{0}; i < xs.size(); ++i) {
        if (i != word && (xs[i] | zs[i]) != 0) return false;
    }

    return true;
}

PauliStringView::MeasurementCorrection PauliStringView::PrepareMeasurement(
    const QubitSize pivot, const BitWordSpan targets) const noexcept {
    assert(targets.size() <= num_words_);
    assert(pivot / kBitsPerWord < targets.size() && GetX(pivot));
    const auto y_count{MeasurementTargetWords(xs_, zs_, pivot, targets)};
    return {(y_count & 1U) != 0, (y_count & 2U) != 0};
}

bool PauliStringView::MeasurementTargets(const QubitSize pivot,
                                         const BitWordSpan targets) const noexcept {
    return PrepareMeasurement(pivot, targets).apply_s_dagger;
}

bool PauliStringView::CleanUp(const QubitSize pivot, const ConstBitWordSpan targets,
                              const bool apply_s_dagger,
                              const std::optional<bool> pivot_outcome) noexcept {
    const bool x{GetX(pivot)};
    const bool z{GetZ(pivot)};
    assert(targets.size() <= num_words_);
    const auto [z_count, overlap_parity]{CleanUpWords(xs_, zs_, targets, x)};
    const bool negative{((z_count & 2U) != 0) != overlap_parity};
    return UpdatePivot(XWords(), ZWords(), pivot, x, z, (z_count & 1U) != 0, negative,
                       apply_s_dagger, pivot_outcome);
}

PhaseExponent PauliStringView::XorWithPhase(const PauliStringView& other,
                                            const QubitSize num_qubits) noexcept {
    const auto num_words{WordCount(num_qubits)};
    assert(num_words <= num_words_ && num_words <= other.num_words_);
    return XorWordsWithPhase(XWords().first(num_words), zs_, other.xs_, other.zs_);
}

}  // namespace stabaal::detail
