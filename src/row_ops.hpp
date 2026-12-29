#ifndef STABAAL_ROW_OPS_HPP
#define STABAAL_ROW_OPS_HPP

#include <cstddef>
#include <optional>

#include "stabaal/detail/bit_ops.hpp"
#include "stabaal/types.hpp"

namespace stabaal::detail {

/** Only the low two bits of a phase exponent matter because i^4 = 1. */
[[nodiscard]] constexpr unsigned ReducePhase(const PhaseExponent exponent) noexcept {
    return static_cast<unsigned>(exponent) & 3U;
}

/**
 * Finish the Cx updates at the pivot, then apply the rotation and optional collapse.
 * Before cleanup, each Z target contributes 1 and each Y target contributes 3
 * to the phase exponent modulo four.
 * @param xs Writable X components of the generator after updating the targets.
 * @param zs Writable Z components of the generator.
 * @param pivot Position of the control qubit for the cleanup Cx gates.
 * @param x X component at the pivot before cleanup.
 * @param z Z component at the pivot before cleanup.
 * @param parity Low bit of the phase exponent from the targets.
 * @param negative High bit of the phase exponent from the targets.
 * @param apply_s_dagger Whether to apply S dagger to the pivot after the Cx gates.
 * @param pivot_outcome If present, also collapse the pivot to this outcome.
 * @return Whether the row sign must be flipped.
 */
[[nodiscard]] inline bool UpdatePivot(const BitWordSpan xs, const BitWordSpan zs,
                                      const QubitSize pivot, const bool x, const bool z,
                                      const bool parity, const bool negative,
                                      const bool apply_s_dagger,
                                      const std::optional<bool> pivot_outcome) noexcept {
    const bool adjusted_z{z != parity};
    const bool rotated_z{adjusted_z != (apply_s_dagger && x)};
    bool flip{negative};
    if (pivot_outcome.has_value()) {
        const bool pivot_flip{adjusted_z && (parity == apply_s_dagger)};
        flip = flip != (*pivot_outcome != pivot_flip);
        SetBit(xs, pivot, rotated_z);
        SetBit(zs, pivot, x);
    } else {
        flip = flip != (adjusted_z ? parity : apply_s_dagger);
        SetBit(zs, pivot, rotated_z);
    }

    return x && flip;
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#define STABAAL_AVX2_DISPATCH
namespace avx2 {

/**
 * Check whether the AVX2 row operations can process a generator of this width.
 * @param words Number of active 64-bit words per component.
 * @return Whether at least four words are active and the CPU supports AVX2 and POPCNT.
 */
[[nodiscard]] bool CanUse(std::size_t words) noexcept;

/**
 * Multiply two Pauli strings in blocks of four words, updating the left-hand string in place.
 * @pre CanUse(xs.size()) is true and each component has at least xs.size() words.
 * @param xs Active X words of the left-hand string.
 * @param zs_data Z words of the left-hand string.
 * @param other_xs_data X words of the right-hand string.
 * @param other_zs_data Z words of the right-hand string.
 * @return Exponent p in [0, 3] for the phase factor i^p, excluding stored signs.
 */
[[nodiscard]] PhaseExponent Multiply(BitWordSpan xs, BitWord* zs_data, const BitWord* other_xs_data,
                                     const BitWord* other_zs_data) noexcept;

/**
 * Apply measurement cleanup and collapse to all generators in one physical basis.
 * Each generator stores signs.size() X words followed by the same number of Z words.
 * Only the first targets.size() words of each component are active.
 * @pre CanUse(targets.size()) is true.
 * @param first_row Start of the contiguous generator storage for this basis.
 * @param signs Writable sign bits for the generators, one bit per slot.
 * @param num_slots Number of generators to update.
 * @param pivot Position to collapse.
 * @param targets Bits marking Cx targets, with the pivot bit cleared.
 * @param apply_s_dagger Whether to apply S dagger to the pivot after the Cx gates.
 * @param pivot_outcome Measurement outcome used to collapse the pivot.
 */
void CleanUpAndCollapse(BitWord* first_row, BitWordSpan signs, QubitSize num_slots, QubitSize pivot,
                        ConstBitWordSpan targets, bool apply_s_dagger, bool pivot_outcome) noexcept;

}  // namespace avx2
#endif

}  // namespace stabaal::detail

#endif
