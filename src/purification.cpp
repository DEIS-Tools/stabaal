#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <optional>
#include <span>
#include <unordered_map>
#include <utility>
#include <vector>

#include "stabaal/detail/bit_ops.hpp"
#include "stabaal/detail/inverse_tableau.hpp"
#include "stabaal/types.hpp"

namespace stabaal::detail {
namespace {

struct Pauli {
    bool x;
    bool z;
};

// Only the x bits of the inverse images X_j and Z_j matter for determinism on |0...0>.
struct GeneratorXs {
    ConstBitWordSpan x;
    ConstBitWordSpan z;

    [[nodiscard]] BitWord Word(const Pauli axis, const std::size_t i) const noexcept {
        return (axis.x ? x[i] : 0) ^ (axis.z ? z[i] : 0);
    }

    // Hash arbitrary length bit vector down to 64-bit
    [[nodiscard]] std::array<BitWord, 3> PauliHashes() const noexcept {
        std::array<BitWord, 3> hashes{};
        constexpr BitWord multiplier{0x9e3779b97f4a7c15ULL};
        for (std::size_t i{0}; i < x.size(); ++i) {
            hashes[0] = hashes[0] * multiplier + x[i];
            hashes[1] = hashes[1] * multiplier + z[i];
            hashes[2] = hashes[2] * multiplier + (x[i] ^ z[i]);
        }

        return hashes;
    }
};

/** Returns a pair if one of the qubits are redundant */
[[nodiscard]] std::optional<std::pair<Pauli, Pauli>> FindPair(const GeneratorXs a,
                                                              const GeneratorXs b) noexcept {
    constexpr std::array<Pauli, 3> axes{{{false, true}, {true, false}, {true, true}}};
    for (const auto first : axes) {
        for (const auto second : axes) {
            std::size_t i{0};
            while (i < a.x.size() && a.Word(first, i) == b.Word(second, i)) ++i;
            if (i == a.x.size()) return std::pair{first, second};
        }
    }

    return std::nullopt;
}

// Reduce one row of [inverse X components | identity] over GF(2). A zero
// left side leaves a product of the original generators on the right.
[[nodiscard]] bool IsDependent(const BitWordSpan row, const std::size_t words,
                               const std::span<BitWordSpan> pivots) noexcept {
    for (std::size_t i{0}; i < words; ++i) {
        while (row[i] != 0) {
            auto& pivot{pivots[i * kBitsPerWord + std::countr_zero(row[i])]};
            if (pivot.empty()) {
                pivot = row;
                return false;
            }

            for (auto j{i}; j < row.size(); ++j) {
                row[j] ^= pivot[j];
            }
        }
    }

    return true;
}

}  // namespace

void InverseTableau::CompressPairs(const std::span<QubitSize> hidden, const bool after_discard) {
    const auto generators = [&](const QubitSize q) {
        return GeneratorXs{GeneratorX(q, Basis::kHadamard), GeneratorX(q, Basis::kComputational)};
    };

    const auto compress = [&](const QubitSize q, const GeneratorXs xs, const std::size_t i) {
        const auto other{hidden[i]};
        if (other == kNoSlot) return false;
        if (const auto pair{FindPair(xs, generators(other))}) {
            RotateToZ(q, pair->first.x, pair->first.z);
            RotateToZ(other, pair->second.x, pair->second.z);
            ApplyCxSlots(q, other);
            assert(!RequiresPurification(other));
            MakeSlotReusable(other);
            hidden[i] = kNoSlot;
            return true;
        }

        return false;
    };

    // Only the newly discarded slot can introduce a pair. After measurement
    // any two slots may match, so index the previously checked slots.
    const bool only_last{after_discard || hidden.size() == 2};
    std::unordered_multimap<BitWord, std::size_t> seen;
    if (!only_last) seen.reserve(3 * hidden.size());
    const auto match = [&](const std::size_t i) {
        const auto q{hidden[i]};
        const auto xs{generators(q)};
        if (only_last) {
            for (std::size_t j{0}; j < i; ++j) {
                if (compress(q, xs, j)) return true;
            }

            return false;
        }

        const auto hashes{xs.PauliHashes()};
        for (const auto hash : hashes) {
            const auto [first, last]{seen.equal_range(hash)};
            for (auto it{first}; it != last; ++it) {
                if (compress(q, xs, it->second)) return true;
            }
        }

        for (const auto hash : hashes) {
            seen.emplace(hash, i);
        }

        return false;
    };

    for (std::size_t i{only_last ? hidden.size() - 1 : 0}; i < hidden.size(); ++i) {
        // After a match only the surviving control can introduce another pair.
        while (match(i)) {
            if (!RequiresPurification(hidden[i])) {
                MakeSlotReusable(hidden[i]);
                break;
            }
        }
    }
}

void InverseTableau::CompressExactly(std::span<QubitSize> hidden) {
    // For h hidden qubits, each independent dependency among the 2h rows
    // fixes one hidden Pauli. Once the rows are independent, the hidden
    // subsystem is maximally mixed and no smaller purification is possible.
    const auto words{WordCount(num_slots_)};
    const auto stride{words + WordCount(2 * hidden.size())};
    std::vector<BitWord> matrix(2 * hidden.size() * stride);
    std::vector<BitWordSpan> pivots(num_slots_);

    // Each hidden slot contributes Z then X. The first dependent row always
    // includes its own slot, which we can use as the target of the CX gates.
    for (std::size_t r{0}; r < 2 * hidden.size();) {
        const auto index{r / 2};
        const auto target{hidden[index]};
        const auto basis{r % 2 == 0 ? Basis::kComputational : Basis::kHadamard};
        const auto xs{GeneratorX(target, basis)};
        const auto row{BitWordSpan{matrix}.subspan(r * stride, stride)};
        const auto product{row.subspan(words)};
        std::copy(xs.begin(), xs.end(), row.begin());
        std::fill(product.begin(), product.end(), 0);
        SetBit(product, r, true);
        if (!IsDependent(row, words, pivots)) {
            ++r;
            continue;
        }

        RotateToZ(target, GetBit(product, 2 * index + 1), GetBit(product, 2 * index));
        for (std::size_t i{0}; i < index; ++i) {
            const bool z{GetBit(product, 2 * i)};
            const bool x{GetBit(product, 2 * i + 1)};
            if (!x && !z) continue;
            RotateToZ(hidden[i], x, z);
            ApplyCxSlots(hidden[i], target);
        }

        assert(!RequiresPurification(target));
        MakeSlotReusable(target);
        // If only the last row was dependent, this was the sole stabilizer.
        if (r + 1 == 2 * hidden.size()) return;
        hidden[index] = hidden.back();
        hidden = hidden.first(hidden.size() - 1);

        // The Clifford gates changed the remaining generator rows.
        std::fill(pivots.begin(), pivots.end(), BitWordSpan{});
        r = 0;
    }
}

}  // namespace stabaal::detail
