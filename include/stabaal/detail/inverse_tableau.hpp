#ifndef STABAAL_DETAIL_INVERSE_TABLEAU_HPP
#define STABAAL_DETAIL_INVERSE_TABLEAU_HPP

#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <utility>

#include "pauli_string_view.hpp"
#include "qubit_ids.hpp"
#include "stabaal/types.hpp"

namespace stabaal::detail {

/**
 * Simulate pure and mixed stabilizer states using an inverse tableau and hidden purification slots.
 */
class InverseTableau {
   public:
    enum class Basis : std::uint8_t {
        kComputational,
        kHadamard,
    };
    struct GateInformation {
        std::string name;
        std::string description;
        std::uint8_t arity;
    };

    /**
     * Create a tableau with num_qubits qubits initialized to |0>^num_qubits.
     * @param num_qubits Number of qubits.
     * @param compression_level Disabled (0), pairwise CX (1), or exact elimination (2).
     * @throws std::invalid_argument If the compression level is outside [0, 2].
     */
    explicit InverseTableau(QubitSize num_qubits, int compression_level = 0);

    /**
     * Copy the state into independent storage.
     * @param other Source tableau.
     */
    InverseTableau(const InverseTableau& other);

    /**
     * Replace this state with an independent copy of other.
     * @param other Source tableau.
     * @return A reference to this tableau.
     */
    InverseTableau& operator=(const InverseTableau& other);

    /**
     * Take ownership of other's tableau storage.
     * @param other Tableau whose storage is transferred.
     */
    InverseTableau(InverseTableau&& other) noexcept = default;

    /**
     * Replace this tableau by taking ownership of other's storage.
     * @param other Tableau whose storage is transferred.
     * @return A reference to this tableau.
     */
    InverseTableau& operator=(InverseTableau&& other) noexcept = default;

    /**
     * Release the tableau storage.
     */
    ~InverseTableau() noexcept = default;

    /**
     * Return the number of active qubits.
     * @return Number of active qubits.
     */
    [[nodiscard]] QubitSize NumQubits() const noexcept;

    /**
     * Allocate a qubit initialized to |0>, reusing a slot or growing storage geometrically.
     * @return The stable id of the allocated qubit.
     */
    QubitId Add();

    /**
     * Discard a qubit.
     * Storage contracts when half of the qubits are unused.
     * @param id Qubit id.
     * @throws std::out_of_range If id is not active.
     */
    void Discard(QubitId id);

    /**
     * Measure qubit q in the X basis and update the state to match the outcome.
     * @param id Qubit id.
     * @return The outcome: false for eigenvalue +1, true for eigenvalue -1.
     */
    bool MeasureX(QubitId id);

    /**
     * Measure qubit q in the Z basis and update the state to match the outcome.
     * @param id Qubit id.
     * @return The outcome: false for eigenvalue +1, true for eigenvalue -1.
     */
    bool MeasureZ(QubitId id);

    /**
     * Measure and discard qubit q in the X basis.
     * @param id Qubit id.
     * @return The outcome: false for eigenvalue +1, true for eigenvalue -1.
     */
    bool MeasureAndDiscardX(QubitId id);

    /**
     * Measure and discard qubit q in the Z basis.
     * @param id Qubit id.
     * @return The outcome: false for eigenvalue +1, true for eigenvalue -1.
     */
    bool MeasureAndDiscardZ(QubitId id);

    /**
     * Check whether measuring q in the X basis is deterministic.
     * @param id Qubit id.
     * @return The outcome: true if the measurement will be deterministic, false otherwise
     * @throws std::out_of_range If id is not active.
     */
    [[nodiscard]] bool IsDeterministicMeasureX(QubitId id) const;

    /**
     * Check whether measuring q in the Z basis is deterministic.
     * @param id Stable qubit id.
     * @return The outcome: true if the measurement will be deterministic, false otherwise
     * @throws std::out_of_range If id is not active.
     */
    [[nodiscard]] bool IsDeterministicMeasureZ(QubitId id) const;

    /**
     * Postselect on the given outcome of an X measurement.
     * @param id Qubit id.
     * @param outcome Desired outcome: false for eigenvalue +1, true for eigenvalue -1.
     * @return The selected outcome, or the existing outcome if deterministic.
     */
    bool PostselectX(QubitId id, bool outcome);

    /**
     * Postselect on the given outcome of a Z measurement.
     * @param id Qubit id.
     * @param outcome Desired outcome: false for eigenvalue +1, true for eigenvalue -1.
     * @return The selected outcome, or the existing outcome if deterministic.
     */
    bool PostselectZ(QubitId id, bool outcome);

    /**
     * Apply a Hadamard gate to qubit q.
     * @param id Qubit id.
     */
    void ApplyH(QubitId id);

    /**
     * Apply an S phase gate to qubit q.
     * @param id Qubit id.
     */
    void ApplyS(QubitId id);

    /**
     * Apply an S† gate to qubit q.
     * @param id Qubit id.
     */
    void ApplySdg(QubitId id);

    /**
     * Apply a √X gate to qubit q.
     * @param id Qubit id.
     */
    void ApplySx(QubitId id);

    /**
     * Apply the identity gate to qubit q.
     * @param id Qubit id.
     */
    void ApplyI(QubitId id);

    /**
     * Apply a Pauli X gate to qubit q.
     * @param id Qubit id.
     */
    void ApplyX(QubitId id);

    /**
     * Apply a Pauli Z gate to qubit q.
     * @param id Qubit id.
     */
    void ApplyZ(QubitId id);

    /**
     * Apply a Pauli Y gate to qubit q.
     * @param id Qubit id.
     */
    void ApplyY(QubitId id);

    /**
     * Apply a controlled X gate with control c and target t.
     * @param control Control qubit id.
     * @param target Target qubit id.
     */
    void ApplyCx(QubitId control, QubitId target);

    /**
     * Apply a controlled Z gate with control c and target t.
     * @param control Control qubit id.
     * @param target Target qubit id.
     */
    void ApplyCz(QubitId control, QubitId target);

    /**
     * Apply a controlled Y gate with control c and target t.
     * @param control Control qubit id.
     * @param target Target qubit id.
     */
    void ApplyCy(QubitId control, QubitId target);

    /**
     * Print stored generators: [a] active, [p] purification, [†] tombstone.
     */
    void Print() const;

    /**
     * Return the persistent bytes owned by this inverse tableau.
     * @return Persistent memory usage in bytes.
     */
    [[nodiscard]] std::size_t MemoryUsage() const noexcept;

    using UnaryGateFunction = void (stabaal::detail::InverseTableau::*)(stabaal::QubitId);

    using BinaryGateFunction = void (stabaal::detail::InverseTableau::*)(stabaal::QubitId,
                                                                         stabaal::QubitId);

    /**
     * Return a struct containing the name, arity and a description of a gate
     * @param gate Pointer to a unary gate function
     * @return information about the gate
     */
    [[nodiscard]] static GateInformation GetGateInformation(UnaryGateFunction gate);

    /**
     * Return a struct containing the name, arity and a description of a gate
     * @param gate Pointer to a binary gate function
     * @return Struct containing information about the gate
     */
    [[nodiscard]] static GateInformation GetGateInformation(BinaryGateFunction gate);

    /**
     * Return pointers to all functions that apply a unary gate
     * @return Array of function pointers to unary gate functions
     */
    [[nodiscard]] static std::array<UnaryGateFunction, 8> SupportedUnaryGates();

    /**
     * Return pointers to all functions that apply a binary gate
     * @return Array of function pointers to binary gate functions
     */
    [[nodiscard]] static std::array<BinaryGateFunction, 3> SupportedBinaryGates();

   private:
    /** Empty storage for growth and contraction. */
    InverseTableau() noexcept = default;

    enum class CompressionLevel : std::uint8_t { kDisabled = 0, kPairwise = 1, kExact = 2 };

    static constexpr QubitSize kNoSlot{std::numeric_limits<QubitSize>::max()};

    std::unique_ptr<BitWord[]> words_;
    QubitSize num_qubits_{0};  // Active qubits visible to the caller.
    QubitSize num_slots_{0};   // Active, hidden and reusable slots.
    QubitSize capacity_{0};    // Allocated slots, including room for growth.
    QubitSize first_free_slot_{kNoSlot};
    QubitSize num_free_slots_{0};
    CompressionLevel compression_level_{CompressionLevel::kDisabled};
    QubitIds ids_;

    /** Supply the current slot flags to the ID manager without storing aliases. */
    [[nodiscard]] QubitIds::Slots IdSlots() const noexcept;

    /** Whether every physical slot is live and its index is also its qubit ID. */
    [[nodiscard]] bool HasDirectIds() const noexcept;

    /**
     * Validate a qubit ID and find its physical tableau slot.
     * @param id Qubit ID to resolve.
     * @return Physical tableau slot for the active qubit.
     * @throws std::out_of_range If the ID is not active.
     */
    [[nodiscard]] QubitSize ResolveQubit(QubitId id) const;

    /**
     * Resolve both operands of a controlled gate before changing either generator.
     * @return Physical slots in control, target order.
     * @throws std::out_of_range If either ID is not active.
     */
    [[nodiscard]] std::pair<QubitSize, QubitSize> ResolveQubits(QubitId control,
                                                                QubitId target) const;

    /**
     * Check whether a discarded qubit must be retained for purification.
     * @param q Physical tableau slot.
     * @return True if X, Y, and Z measurements are all nondeterministic.
     */
    [[nodiscard]] bool RequiresPurification(QubitSize q) const noexcept;

    /**
     * Find the next reusable physical slot and update the cached index.
     */
    void AdvanceFreeSlot() noexcept;

    /**
     * Append a physical slot initialized to |0>, growing storage if needed.
     * @return Index of the appended physical slot.
     */
    [[nodiscard]] QubitSize AppendSlot();

    /**
     * Reset a pure product qubit to |0> for reuse.
     * @param q Physical tableau slot.
     */
    void ResetProductSlot(QubitSize q) noexcept;

    /**
     * Reset a product slot and mark its storage reusable.
     * @param q Physical tableau slot.
     */
    void MakeSlotReusable(QubitSize q) noexcept;

    /**
     * Reclaim hidden slots that became product qubits after measurement.
     */
    void ReclaimPurificationSlots() noexcept;

    /** Compress hidden qubits after a discard or, with no new slot, after measurement. */
    void CompressPurification(QubitSize new_slot = kNoSlot) noexcept;

    /** Eliminate weight-two stabilizers. On discard the new slot comes last. */
    void CompressPairs(std::span<QubitSize> hidden, bool after_discard);

    /** Eliminate all stabilizers supported entirely on hidden qubits. */
    void CompressExactly(std::span<QubitSize> hidden);

    /** Packed X component of the inverse generator for a logical basis. */
    [[nodiscard]] ConstBitWordSpan GeneratorX(QubitSize q, Basis basis) const noexcept;

    /** Rotate a nonidentity Pauli on a physical slot into the Z basis. */
    void RotateToZ(QubitSize q, bool x, bool z) noexcept;

    /** Apply gates to already resolved physical slots, including hidden qubits. */
    void ApplyHSlot(QubitSize q) noexcept;
    void ApplySSlot(QubitSize q) noexcept;
    void ApplySdgSlot(QubitSize q) noexcept;
    void ApplyCxSlots(QubitSize control, QubitSize target) noexcept;

    /**
     * Replace the destination generator with i^correction times dst * src.
     * @param dst Physical slot of the destination generator.
     * @param dst_basis Physical basis index of the destination.
     * @param src Physical slot of the source generator.
     * @param src_basis Physical basis index of the source.
     * @param correction Exponent for phase correction.
     */
    void MultiplyRow(QubitSize dst, std::size_t dst_basis, QubitSize src, std::size_t src_basis,
                     PhaseExponent correction) noexcept;

    /**
     * Apply a phase operation to a physical tableau slot.
     * @param q Physical tableau slot.
     * @param phase_rule Phase exponent used to update the generator sign.
     */
    void ApplyPhase(QubitSize q, PhaseExponent phase_rule) noexcept;

    /**
     * Remove reusable slots and shrink storage when the threshold is met and allocation succeeds.
     */
    void Contract() noexcept;

    /**
     * Remove a reset product slot while preserving the remaining tableau state.
     * @param q Physical tableau slot to remove.
     * @param targets Scratch space for packed target bits.
     * @param origins Original physical slot indices, updated when slots move.
     */
    void RemoveProductSlot(QubitSize q, BitWordSpan targets, std::span<QubitSize> origins) noexcept;

    /**
     * Return the total word count for generator components and flags at the given capacity.
     * @param capacity Number of qubits the tableau can hold currently.
     * @return Total number of words required for components and flags.
     */
    [[nodiscard]] static std::size_t NumWords(QubitSize capacity) noexcept;

    /**
     * Return a writable view of packed bits in a row.
     * @param row Row index.
     * @return A view of the selected row, including spare capacity.
     */
    [[nodiscard]] BitWordSpan RowWords(std::size_t row) noexcept;

    /**
     * Return a read-only view of packed bits in a row.
     * @param row Row index.
     * @return A view of the selected row, including spare capacity.
     */
    [[nodiscard]] ConstBitWordSpan RowWords(std::size_t row) const noexcept;

    /**
     * Return a writable view of packed flags.
     * @param index Storage group: 0/1 signs, 2 swaps, 3 tombstones, 4 purification slots.
     * @return A view of the selected packed flags.
     */
    [[nodiscard]] BitWordSpan Flags(std::size_t index) noexcept;

    /**
     * Return a read-only view of packed flags.
     * @param index Storage group: 0/1 signs, 2 swaps, 3 tombstones, 4 purification slots.
     * @return A view of the selected packed flags.
     */
    [[nodiscard]] ConstBitWordSpan Flags(std::size_t index) const noexcept;

    /**
     * Return storage group 0 or 1 for the requested generator and basis, accounting for basis
     * swaps.
     * @param generator_index Generator number.
     * @param basis Generator basis.
     * @return Storage group index, either 0 or 1.
     */
    [[nodiscard]] std::size_t PhysicalBasis(QubitSize generator_index, Basis basis) const noexcept;

    /**
     * Return a writable view of the selected generator, accounting for basis swaps.
     * @param generator_index Generator number.
     * @param basis Basis to get generator in.
     * @return A writable view of the generator's X and Z components.
     */
    [[nodiscard]] PauliStringView Generator(QubitSize generator_index, Basis basis) noexcept;

    /**
     * Return a writable view of the selected generator, not accounting for basis swaps.
     * @param generator_index Generator number.
     * @param basis Basis to get generator in.
     * @return A writable view of the stored generator's components.
     */
    [[nodiscard]] PauliStringView PhysicalGenerator(QubitSize generator_index,
                                                    std::size_t basis) noexcept;

    /**
     * Return the selected generator's sign: false for +, true for -.
     * @param generator_index Generator number.
     * @param basis Generator basis.
     * @return The sign: false for positive, true for negative.
     */
    [[nodiscard]] bool Sign(QubitSize generator_index, Basis basis) const noexcept;

    /**
     * Toggle the selected generator's sign in the logical basis.
     * @param generator_index Generator number.
     * @param basis Generator basis.
     */
    void FlipSign(QubitSize generator_index, Basis basis) noexcept;

    /**
     * Copy generator components and flags from other into already allocated storage.
     * The destination capacity must accommodate all of other's stored slots.
     * Does not update the active qubit count or allocate storage.
     * @param other Source tableau.
     */
    void CopyRows(const InverseTableau& other) noexcept;

    /**
     * Measure qubit q in the selected basis, collapsing the state only if the outcome is random.
     * @param q Qubit index.
     * @param basis Generator basis.
     * @param postselected_outcome Desired outcome for a random measurement, if provided.
     * @return The outcome: false for eigenvalue +1, true for eigenvalue -1.
     */
    bool Measure(QubitSize q, Basis basis, std::optional<bool> postselected_outcome = std::nullopt);

    /**
     * Check whether measuring in the selected basis is deterministic.
     * @param q Qubit index.
     * @param basis the basis to measure in.
     * @return the outcome: true if the measurement will be deterministic, false otherwise
     */
    [[nodiscard]] bool IsDeterministicMeasure(QubitSize q, Basis basis) const noexcept;

    /**
     * Return the first X or Y position in the measured generator, or num_slots_ if deterministic.
     */
    [[nodiscard]] QubitSize MeasurementPivot(QubitSize q, Basis basis) const noexcept;

    /**
     * Clean up and collapse each generator in one pass.
     * @param pivot Control position for the cleanup Cx gates.
     * @param targets Packed bits marking target positions, excluding the pivot.
     * @param apply_s_dagger Whether to apply S dagger to the pivot after the Cx gates.
     * @param pivot_outcome Outcome of the pivot measurement.
     */
    void CleanUpAndCollapse(QubitSize pivot, ConstBitWordSpan targets, bool apply_s_dagger,
                            bool pivot_outcome) noexcept;

    /**
     * Collapse when there are no cleanup gates.
     * @param pivot Position selected during cleanup.
     * @param pivot_outcome Pivot outcome for the collapse.
     */
    void Collapse(QubitSize pivot, bool pivot_outcome) noexcept;

    /**
     * Clean up and collapse the tableau for a nondeterministic measurement.
     * The generator for qubit q in basis b must contain an X component.
     * @param q Qubit index.
     * @param b Measurement basis.
     * @param pivot First X or Y position in the measured generator.
     * @param postselected_outcome Desired outcome, or std::nullopt to sample it.
     * @return The outcome: false for eigenvalue +1, true for eigenvalue -1.
     */
    bool RandomMeasurement(QubitSize q, Basis b, QubitSize pivot,
                           std::optional<bool> postselected_outcome);
};

}  // namespace stabaal::detail

#endif
