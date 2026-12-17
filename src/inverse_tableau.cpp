#include "stabaal/detail/inverse_tableau.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <memory>
#include <new>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "row_ops.hpp"
#include "stabaal/detail/bit_ops.hpp"
#include "stabaal/detail/pauli_string_view.hpp"
#include "stabaal/detail/random.hpp"
#include "stabaal/types.hpp"

namespace stabaal::detail {

namespace {

constexpr std::size_t kBasisCount{2};
constexpr std::size_t kPauliComponents{2};
constexpr std::size_t kSwapFlags{kBasisCount};
constexpr std::size_t kTombstoneFlags{3};
constexpr std::size_t kPurificationFlags{4};
constexpr std::size_t kFlagArrays{kBasisCount + 3};
constexpr std::size_t kStackTargetWords{16};
constexpr QubitSize kGrowthDivisor{4};

// The complete QubitSize range needs up to twice its bit width for storage sizes.
static_assert(std::numeric_limits<std::size_t>::digits >=
              2 * std::numeric_limits<QubitSize>::digits);

// Widen the slot count before rounding up so the addition cannot overflow.
[[nodiscard]] std::size_t RowStride(const QubitSize slots) noexcept {
    return (std::size_t{slots} + kBitsPerWord - 1) / kBitsPerWord;
}

template <std::size_t Words>
[[nodiscard]] PhaseExponent MultiplyPacked(const BitWordSpan words, const std::size_t dst,
                                           const std::size_t src) noexcept {
    constexpr auto size{kPauliComponents * Words};
    return XorPackedWithPhase(words.subspan(dst * size).first<size>(),
                              words.subspan(src * size).first<size>());
}

}  // namespace

std::size_t InverseTableau::NumWords(const QubitSize capacity) noexcept {
    return (std::size_t{4} * capacity + kFlagArrays) * RowStride(capacity);
}

BitWordSpan InverseTableau::RowWords(const std::size_t row) noexcept {
    const auto stride{RowStride(capacity_)};
    return BitWordSpan{words_.get(), NumWords(capacity_)}.subspan(row * stride, stride);
}

ConstBitWordSpan InverseTableau::RowWords(const std::size_t row) const noexcept {
    const auto stride{RowStride(capacity_)};
    return ConstBitWordSpan{words_.get(), NumWords(capacity_)}.subspan(row * stride, stride);
}

BitWordSpan InverseTableau::Flags(const std::size_t index) noexcept {
    return RowWords(std::size_t{4} * capacity_ + index);
}

ConstBitWordSpan InverseTableau::Flags(const std::size_t index) const noexcept {
    return RowWords(std::size_t{4} * capacity_ + index);
}

std::size_t InverseTableau::PhysicalBasis(const QubitSize generator_index,
                                          const Basis basis) const noexcept {
    const auto swapped{static_cast<std::size_t>(GetBit(Flags(kSwapFlags), generator_index))};
    return static_cast<std::size_t>(basis) ^ swapped;
}

PauliStringView InverseTableau::Generator(const QubitSize generator_index,
                                          const Basis basis) noexcept {
    return PhysicalGenerator(generator_index, PhysicalBasis(generator_index, basis));
}

PauliStringView InverseTableau::PhysicalGenerator(const QubitSize generator_index,
                                                  const std::size_t basis) noexcept {
    const auto row{kPauliComponents * (basis * capacity_ + generator_index)};
    const auto stride{RowStride(capacity_)};
    const BitWordSpan words{words_.get(), NumWords(capacity_)};
    const auto generator{words.subspan(row * stride, kPauliComponents * stride)};
    return {generator.first(stride), generator.last(stride)};
}

bool InverseTableau::Sign(const QubitSize generator_index, const Basis basis) const noexcept {
    return GetBit(Flags(PhysicalBasis(generator_index, basis)), generator_index);
}

void InverseTableau::FlipSign(const QubitSize generator_index, const Basis basis) noexcept {
    FlipBit(Flags(PhysicalBasis(generator_index, basis)), generator_index);
}

InverseTableau::InverseTableau(const QubitSize num_qubits)
    : words_{
          num_qubits == 0 ? nullptr : std::make_unique<BitWord[]>(NumWords(num_qubits)),
      },
      num_qubits_{num_qubits},
      num_slots_{num_qubits},
      capacity_{num_qubits} {
    for (QubitSize i{0}; i < num_qubits; ++i) {
        Generator(i, Basis::kComputational).SetZ(i);
        Generator(i, Basis::kHadamard).SetX(i);
    }
}

void InverseTableau::CopyRows(const InverseTableau& other) noexcept {
    const auto used_words{RowStride(other.num_slots_)};
    if (used_words == 0) {
        return;
    }

    if (capacity_ == other.capacity_) {
        std::copy_n(other.words_.get(), NumWords(capacity_), words_.get());
        return;
    }

    for (std::size_t basis{0}; basis < kBasisCount; ++basis) {
        for (QubitSize generator_index{0}; generator_index < other.num_slots_; ++generator_index) {
            for (std::size_t axis{0}; axis < kPauliComponents; ++axis) {
                const auto source{
                    other.RowWords(kPauliComponents * (basis * other.capacity_ + generator_index) +
                                   axis),
                };
                const auto target{
                    RowWords(kPauliComponents * (basis * capacity_ + generator_index) + axis),
                };
                std::copy_n(source.data(), used_words, target.data());
            }
        }
    }

    for (std::size_t i{0}; i < kFlagArrays; ++i) {
        std::copy_n(other.Flags(i).data(), used_words, Flags(i).data());
    }
}

InverseTableau::InverseTableau(const InverseTableau& other)
    : words_{
          other.num_slots_ == 0
              ? nullptr
              : std::make_unique_for_overwrite<BitWord[]>(NumWords(other.num_slots_)),
      },
      num_qubits_{other.num_qubits_},
      num_slots_{other.num_slots_},
      capacity_{other.num_slots_},
      first_free_slot_{other.first_free_slot_},
      num_free_slots_{other.num_free_slots_},
      num_ids_{other.num_ids_},
      id_map_capacity_{other.num_ids_},
      first_free_id_{other.first_free_id_},
      highest_id_version_{other.highest_id_version_} {
    CopyRows(other);
    if (other.id_mappings_) {
        const auto count{id_map_capacity_ != 0 ? std::size_t{2} * id_map_capacity_ : capacity_};
        id_mappings_ = std::make_unique_for_overwrite<std::uint32_t[]>(count);
        std::copy_n(other.id_mappings_.get(), count, id_mappings_.get());
    }
}

InverseTableau& InverseTableau::operator=(const InverseTableau& other) {
    if (this == &other) {
        return *this;
    }

    if (words_ && capacity_ == other.num_slots_) {
        const auto count{other.id_map_capacity_ != 0 ? std::size_t{2} * other.num_ids_ : capacity_};
        auto versions{other.id_mappings_ ? std::make_unique_for_overwrite<std::uint32_t[]>(count)
                                         : nullptr};
        if (versions) {
            std::copy_n(other.id_mappings_.get(), count, versions.get());
        }

        CopyRows(other);
        num_qubits_ = other.num_qubits_;
        num_slots_ = other.num_slots_;
        first_free_slot_ = other.first_free_slot_;
        num_free_slots_ = other.num_free_slots_;
        num_ids_ = other.num_ids_;
        id_map_capacity_ = other.num_ids_;
        first_free_id_ = other.first_free_id_;
        id_mappings_ = std::move(versions);
        highest_id_version_ = other.highest_id_version_;
    } else {
        *this = InverseTableau{other};
    }

    return *this;
}

QubitSize InverseTableau::NumQubits() const noexcept { return num_qubits_; }

std::uint32_t InverseTableau::Version(const QubitSize id_slot) const noexcept {
    if (!id_mappings_) {
        return static_cast<std::uint32_t>(highest_id_version_);
    }

    const auto count{id_map_capacity_ != 0 ? std::size_t{2} * id_map_capacity_ : capacity_};
    const auto offset{id_map_capacity_ != 0 ? std::size_t{2} * id_slot + 1 : id_slot};
    return std::span<const std::uint32_t>{id_mappings_.get(), count}[offset];
}

std::uint32_t& InverseTableau::Version(const QubitSize id_slot) noexcept {
    assert(id_mappings_);
    const auto count{id_map_capacity_ != 0 ? std::size_t{2} * id_map_capacity_ : capacity_};
    const auto offset{id_map_capacity_ != 0 ? std::size_t{2} * id_slot + 1 : id_slot};
    return std::span{id_mappings_.get(), count}[offset];
}

QubitSize InverseTableau::IdIndex(const QubitSize id_slot) const noexcept {
    assert(id_map_capacity_ != 0);
    return std::span<const std::uint32_t>{
        id_mappings_.get(), std::size_t{2} * id_map_capacity_}[std::size_t{2} * id_slot];
}

QubitSize& InverseTableau::IdIndex(const QubitSize id_slot) noexcept {
    assert(id_map_capacity_ != 0);
    return std::span{id_mappings_.get(),
                     std::size_t{2} * id_map_capacity_}[std::size_t{2} * id_slot];
}

bool InverseTableau::IsActiveSlot(const QubitSize slot) const noexcept {
    const auto word{slot / kBitsPerWord};
    const auto inactive{Flags(kTombstoneFlags)[word] | Flags(kPurificationFlags)[word]};
    return ((inactive >> (slot % kBitsPerWord)) & 1U) == 0;
}

bool InverseTableau::HasDirectIds() const noexcept {
    return !id_mappings_ && highest_id_version_ == 0 && num_qubits_ == num_slots_;
}

std::pair<QubitSize, QubitSize> InverseTableau::ResolveQubits(const QubitId control,
                                                              const QubitId target) const {
    if (HasDirectIds() && control < num_slots_ && target < num_slots_) {
        return {static_cast<QubitSize>(control), static_cast<QubitSize>(target)};
    }

    return {ResolveSlot(control), ResolveSlot(target)};
}

QubitSize InverseTableau::ResolveQubit(const QubitId id) const {
    if (HasDirectIds() && id < num_slots_) {
        return static_cast<QubitSize>(id);
    }
    return ResolveSlot(id);
}

QubitSize InverseTableau::ResolveSlot(const QubitId id) const {
    const auto slot{static_cast<QubitSize>(id)};
    const auto version{static_cast<std::uint32_t>(id >> 32U)};
    if (!id_mappings_) {
        if (slot < num_slots_ && version == highest_id_version_ && IsActiveSlot(slot)) return slot;
    } else if (id_map_capacity_ == 0) {
        if (slot < num_slots_ && (version & 1U) == 0 && Version(slot) == version) return slot;
    } else if (slot < num_ids_ && (version & 1U) == 0 && Version(slot) == version) {
        return IdIndex(slot);
    }

    throw std::out_of_range{"Qubit id is not active"};
}

void InverseTableau::MapIds() {
    if (id_map_capacity_ != 0) {
        return;
    }

    assert(num_slots_ != 0);
    auto mapped{std::make_unique_for_overwrite<std::uint32_t[]>(std::size_t{2} * num_slots_)};
    const std::span entries{mapped.get(), std::size_t{2} * num_slots_};
    QubitSize free_id{kNoSlot};
    for (QubitSize slot{0}; slot < num_slots_; ++slot) {
        auto version{std::as_const(*this).Version(slot)};
        if (GetBit(Flags(kTombstoneFlags), slot) || GetBit(Flags(kPurificationFlags), slot)) {
            version |= 1U;
            entries[std::size_t{2} * slot] = free_id;
            if (version != std::numeric_limits<std::uint32_t>::max()) {
                free_id = slot;
            }
        } else {
            entries[std::size_t{2} * slot] = slot;
        }

        entries[std::size_t{2} * slot + 1] = version;
    }

    id_mappings_ = std::move(mapped);
    num_ids_ = num_slots_;
    id_map_capacity_ = num_slots_;
    first_free_id_ = free_id;
}

void InverseTableau::ReserveId() {
    if (num_ids_ == kNoSlot) {
        throw std::length_error{"Qubit id slots exhausted"};
    }

    if (num_ids_ < id_map_capacity_) {
        return;
    }

    const auto growth{std::min(std::max(id_map_capacity_ / kGrowthDivisor, QubitSize{1}),
                               kNoSlot - id_map_capacity_)};
    const auto capacity{id_map_capacity_ + growth};
    auto entries{std::make_unique_for_overwrite<std::uint32_t[]>(std::size_t{2} * capacity)};
    std::copy_n(id_mappings_.get(), std::size_t{2} * num_ids_, entries.get());
    id_mappings_ = std::move(entries);
    id_map_capacity_ = capacity;
}

void InverseTableau::AdvanceFreeSlot() noexcept {
    assert(num_free_slots_ != 0);
    const auto num_words{RowStride(num_slots_)};
    const auto tombstones{Flags(kTombstoneFlags)};
    for (auto word{first_free_slot_ / kBitsPerWord}; word < num_words; ++word) {
        const auto free{tombstones[word]};
        if (free != 0) {
            first_free_slot_ = static_cast<QubitSize>(word * kBitsPerWord + std::countr_zero(free));
            return;
        }
    }

    assert(false && "Reusable slot count disagrees with tombstones");
}

QubitSize InverseTableau::AppendSlot() {
    if (num_slots_ == std::numeric_limits<QubitSize>::max()) {
        throw std::length_error{"Too many stored qubit slots"};
    }

    if (num_slots_ == capacity_) {
        const auto growth{std::max(capacity_ / kGrowthDivisor, QubitSize{1})};
        const auto extra{std::min(growth, std::numeric_limits<QubitSize>::max() - capacity_)};
        InverseTableau grown{0};
        grown.capacity_ = capacity_ + extra;
        grown.words_ = std::make_unique<BitWord[]>(NumWords(grown.capacity_));
        grown.CopyRows(*this);
        if (id_mappings_ && id_map_capacity_ == 0) {
            grown.id_mappings_ = std::make_unique<std::uint32_t[]>(grown.capacity_);
            std::copy_n(id_mappings_.get(), num_slots_, grown.id_mappings_.get());
        }

        words_ = std::move(grown.words_);
        if (id_map_capacity_ == 0) {
            id_mappings_ = std::move(grown.id_mappings_);
        }

        capacity_ = grown.capacity_;
    }

    const auto index{num_slots_++};
    Generator(index, Basis::kComputational).SetZ(index);
    Generator(index, Basis::kHadamard).SetX(index);
    return index;
}

QubitId InverseTableau::Add() {
    if (num_qubits_ == std::numeric_limits<QubitSize>::max()) {
        throw std::length_error{"Too many qubits"};
    }

    if (id_map_capacity_ != 0 && first_free_id_ == kNoSlot) {
        ReserveId();
    }

    if (highest_id_version_ > std::numeric_limits<std::uint32_t>::max()) {
        throw std::length_error{"Qubit versions exhausted"};
    }

    const auto slot{first_free_slot_};
    if (slot != kNoSlot && !id_mappings_) {
        id_mappings_ = std::make_unique_for_overwrite<std::uint32_t[]>(capacity_);
        const std::span versions{id_mappings_.get(), capacity_};
        const auto tombstones{Flags(kTombstoneFlags)};
        const auto purification{Flags(kPurificationFlags)};
        for (QubitSize q{0}; q < capacity_; ++q) {
            versions[q] =
                static_cast<std::uint32_t>(highest_id_version_) +
                static_cast<std::uint32_t>(GetBit(tombstones, q) || GetBit(purification, q));
        }
    }

    const auto index{slot != kNoSlot ? slot : AppendSlot()};
    QubitSize id_slot{index};
    auto version{static_cast<std::uint32_t>(highest_id_version_)};
    if (id_map_capacity_ != 0) {
        if (first_free_id_ != kNoSlot) {
            id_slot = first_free_id_;
            first_free_id_ = IdIndex(id_slot);
            version = Version(id_slot) + 1;
        } else {
            id_slot = num_ids_++;
        }

        IdIndex(id_slot) = index;
        Version(id_slot) = version;
    } else if (id_mappings_) {
        if (slot != kNoSlot) {
            version = Version(slot) + 1;
        }

        Version(index) = version;
    }
    highest_id_version_ = std::max(highest_id_version_, std::uint64_t{version});
    if (slot != kNoSlot) {
        SetBit(Flags(kTombstoneFlags), slot, false);
        if (--num_free_slots_ == 0) {
            first_free_slot_ = kNoSlot;
        } else {
            AdvanceFreeSlot();
        }
    }

    ++num_qubits_;
    return (QubitId{version} << 32U) | id_slot;
}

void InverseTableau::ResetProductSlot(const QubitSize q) noexcept {
    if (!IsDeterministicMeasure(q, Basis::kComputational)) {
        if (!IsDeterministicMeasure(q, Basis::kHadamard)) {
            ApplyPhase(q, 1);
        }
        FlipBit(Flags(kSwapFlags), q);
    }

    if (Sign(q, Basis::kComputational)) {
        FlipSign(q, Basis::kComputational);
    }
}

void InverseTableau::MakeSlotReusable(const QubitSize q) noexcept {
    ResetProductSlot(q);
    SetBit(Flags(kPurificationFlags), q, false);
    SetBit(Flags(kTombstoneFlags), q, true);
    ++num_free_slots_;
    first_free_slot_ = std::min(first_free_slot_, q);
}

void InverseTableau::ReclaimPurificationSlots() noexcept {
    if (num_qubits_ == num_slots_ - num_free_slots_) {
        return;
    }

    const auto previous_free_slots{num_free_slots_};
    const auto purification{Flags(kPurificationFlags).first(RowStride(num_slots_))};
    for (std::size_t word{0}; word < purification.size(); ++word) {
        auto slots{purification[word]};
        while (slots != 0) {
            const auto bit{std::countr_zero(slots)};
            slots &= slots - 1;
            const auto q{static_cast<QubitSize>(word * kBitsPerWord + bit)};
            if (!RequiresPurification(q)) {
                MakeSlotReusable(q);
            }
        }
    }

    if (num_free_slots_ != previous_free_slots) {
        Contract();
    }
}

void InverseTableau::Discard(const QubitId id) {
    const auto q{ResolveQubit(id)};
    const auto id_slot{static_cast<QubitSize>(id)};
    const bool pure{!RequiresPurification(q)};
    if (id_map_capacity_ == 0 && id_mappings_ &&
        Version(id_slot) == std::numeric_limits<std::uint32_t>::max() - 1) {
        MapIds();
    }

    if (id_mappings_) {
        ++Version(id_slot);
    }

    if (id_map_capacity_ != 0) {
        IdIndex(id_slot) = first_free_id_;
        if (Version(id_slot) != std::numeric_limits<std::uint32_t>::max()) {
            first_free_id_ = id_slot;
        }
    }

    if (pure) {
        MakeSlotReusable(q);
    } else {
        SetBit(Flags(kPurificationFlags), q, true);
    }

    --num_qubits_;
    Contract();
}

void InverseTableau::RemoveProductSlot(const QubitSize q, const BitWordSpan targets,
                                       const std::span<QubitSize> origins) noexcept {
    const auto num_words{RowStride(num_slots_)};
    const auto used{targets.first(num_words)};
    const auto z_row{kPauliComponents * (PhysicalBasis(q, Basis::kComputational) * capacity_ + q)};
    std::copy_n(RowWords(z_row + 1).begin(), num_words, used.begin());
    QubitSize pivot{0};
    while (!GetBit(used, pivot)) {
        ++pivot;
    }

    SetBit(used, pivot, false);
    if (std::any_of(used.begin(), used.end(), [](const auto word) { return word != 0; })) {
        for (std::size_t basis{0}; basis < kBasisCount; ++basis) {
            const auto signs{Flags(basis)};
            for (QubitSize gen{0}; gen < num_slots_; ++gen) {
                const auto row{kPauliComponents * (basis * capacity_ + gen)};
                PauliStringView reversed{RowWords(row + 1), RowWords(row)};
                FlipBit(signs, gen, reversed.CleanUp(pivot, used, false));
            }
        }
    }

    const auto last{num_slots_ - 1};
    for (std::size_t basis{0}; basis < kBasisCount; ++basis) {
        for (QubitSize gen{0}; gen < num_slots_; ++gen) {
            const auto row{kPauliComponents * (basis * capacity_ + gen)};
            for (std::size_t axis{0}; axis < kPauliComponents; ++axis) {
                const auto bits{RowWords(row + axis)};
                SetBit(bits, pivot, GetBit(bits, last));
                SetBit(bits, last, false);
            }
        }

        if (q != last) {
            for (std::size_t axis{0}; axis < kPauliComponents; ++axis) {
                const auto source{RowWords(kPauliComponents * (basis * capacity_ + last) + axis)};
                const auto target{RowWords(kPauliComponents * (basis * capacity_ + q) + axis)};
                std::copy(source.begin(), source.end(), target.begin());
            }
        }
    }

    for (std::size_t flag{0}; flag < kFlagArrays; ++flag) {
        SetBit(Flags(flag), q, GetBit(Flags(flag), last));
        SetBit(Flags(flag), last, false);
    }

    origins[q] = origins[last];
    --num_slots_;
}

void InverseTableau::Contract() noexcept try {
    if (num_qubits_ == 0 && highest_id_version_ < std::numeric_limits<std::uint32_t>::max() - 1) {
        words_.reset();
        id_mappings_.reset();
        num_slots_ = 0;
        capacity_ = 0;
        num_free_slots_ = 0;
        first_free_slot_ = kNoSlot;
        num_ids_ = 0;
        id_map_capacity_ = 0;
        first_free_id_ = kNoSlot;
        highest_id_version_ += 2;
        return;
    }

    const auto retained{num_slots_ - num_free_slots_};
    if (num_free_slots_ == 0 || retained > capacity_ / 2) {
        return;
    }

    InverseTableau compacted{0};
    compacted.capacity_ = retained;

    compacted.words_ = std::make_unique<BitWord[]>(NumWords(retained));
    std::vector<BitWord> targets(RowStride(num_slots_));
    std::vector<QubitSize> origins(num_slots_);
    std::vector<QubitSize> relocation(num_slots_, kNoSlot);
    for (QubitSize q{0}; q < num_slots_; ++q) {
        origins[q] = q;
    }

    MapIds();
    QubitSize q{0};
    while (q < num_slots_) {
        if (GetBit(Flags(kTombstoneFlags), q)) {
            RemoveProductSlot(q, targets, origins);
        } else {
            ++q;
        }
    }

    for (QubitSize index{0}; index < num_slots_; ++index) {
        relocation[origins[index]] = index;
    }

    for (QubitSize id_slot{0}; id_slot < num_ids_; ++id_slot) {
        if ((Version(id_slot) & 1U) == 0) {
            IdIndex(id_slot) = relocation[IdIndex(id_slot)];
        }
    }

    compacted.CopyRows(*this);
    words_ = std::move(compacted.words_);
    capacity_ = retained;
    num_free_slots_ = 0;
    first_free_slot_ = kNoSlot;
} catch (const std::bad_alloc&) {
    // Contraction failed but the tableau is still valid
    return;
}

// Hardware POPCNT
__attribute__((target_clones("popcnt", "default"))) void InverseTableau::CleanUpAndCollapse(
    const QubitSize pivot, const ConstBitWordSpan targets, const bool apply_s_dagger,
    const bool pivot_outcome) noexcept {
    const auto clean = [&](const auto used) {
        for (std::size_t basis{0}; basis < kBasisCount; ++basis) {
            const auto signs{Flags(basis)};
            for (QubitSize generator_index{0}; generator_index < num_slots_; ++generator_index) {
                auto gen{PhysicalGenerator(generator_index, basis)};
                const bool flip{gen.CleanUp(pivot, used, apply_s_dagger, pivot_outcome)};
                FlipBit(signs, generator_index, flip);
            }
        }
    };

    // Select the row width once per measurement so short cleanup loops can be unrolled.
    switch (targets.size()) {
        case 1:
            clean(targets.first<1>());
            return;
        case 2:
            clean(targets.first<2>());
            return;
        case 3:
            clean(targets.first<3>());
            return;
        default:
            break;
    }
#ifdef STABAAL_AVX2_DISPATCH
    if (avx2::CanUse(targets.size())) {
        for (std::size_t basis{0}; basis < kBasisCount; ++basis) {
            const auto first_row{RowWords(kPauliComponents * basis * capacity_)};
            avx2::CleanUpAndCollapse(first_row.data(), Flags(basis), num_slots_, pivot, targets,
                                     apply_s_dagger, pivot_outcome);
        }

        return;
    }
#endif
    clean(targets);
}

void InverseTableau::Collapse(const QubitSize pivot, const bool p) noexcept {
    for (std::size_t basis{0}; basis < kBasisCount; ++basis) {
        const auto signs{Flags(basis)};
        for (QubitSize generator_index{0}; generator_index < num_slots_; ++generator_index) {
            auto gen{PhysicalGenerator(generator_index, basis)};
            const bool x{gen.GetX(pivot)};
            const bool z{gen.GetZ(pivot)};
            if (!x && !z) continue;
            const bool flip{x && (p != z)};
            gen.SwapXZ(pivot);
            FlipBit(signs, generator_index, flip);
        }
    }
}

bool InverseTableau::RandomMeasurement(const QubitSize q, const Basis b, const QubitSize pivot,
                                       std::optional<bool> postselected_outcome) {
    const auto basis{PhysicalBasis(q, b)};
    const auto gen{PhysicalGenerator(q, basis)};
    const auto partner{PhysicalGenerator(q, basis ^ 1U)};
    const bool isolated{gen.IsLocalTo(pivot, num_slots_) && partner.IsLocalTo(pivot, num_slots_)};
    const auto num_words{isolated ? 0 : RowStride(num_slots_)};
    std::array<BitWord, kStackTargetWords> local_targets{};
    std::vector<BitWord> heap_targets(num_words > local_targets.size() ? num_words : 0);
    const BitWordSpan targets{heap_targets.empty() ? local_targets.data() : heap_targets.data(),
                              num_words};
    const auto correction{isolated ? PauliStringView::MeasurementCorrection{gen.GetZ(pivot), false}
                                   : gen.PrepareMeasurement(pivot, targets)};

    bool pivot_outcome{false};
    if (postselected_outcome.has_value()) {
        const bool sign_after_cleanup{Sign(q, b) != correction.flip_sign};
        pivot_outcome = *postselected_outcome != sign_after_cleanup;
    } else {
        static thread_local Sfc64 engine;
        static thread_local Random<Sfc64::result_type> random;
        pivot_outcome = random(engine);
    }

    if (isolated) {
        for (std::size_t axis{0}; axis < kBasisCount; ++axis) {
            auto row{PhysicalGenerator(q, axis)};
            const bool flip{row.CleanUp(pivot, {}, correction.apply_s_dagger, pivot_outcome)};
            FlipBit(Flags(axis), q, flip);
        }
    } else if (correction.apply_s_dagger ||
               std::any_of(targets.begin(), targets.end(),
                           [](const auto word) { return word != 0; })) {
        CleanUpAndCollapse(pivot, targets, correction.apply_s_dagger, pivot_outcome);
    } else {
        Collapse(pivot, pivot_outcome);
    }

    const auto outcome{Sign(q, b)};
    ReclaimPurificationSlots();
    return outcome;
}

bool InverseTableau::Measure(const QubitSize q, const Basis basis,
                             const std::optional<bool> postselected_outcome) {
    const auto pivot{MeasurementPivot(q, basis)};
    if (pivot == num_slots_) return Sign(q, basis);
    return RandomMeasurement(q, basis, pivot, postselected_outcome);
}

QubitSize InverseTableau::MeasurementPivot(const QubitSize q, const Basis basis) const noexcept {
    assert(q < num_slots_);
    const auto row{kPauliComponents * (PhysicalBasis(q, basis) * capacity_ + q)};
    const auto words{RowWords(row).first(RowStride(num_slots_))};
    for (std::size_t i{0}; i < words.size(); ++i) {
        if (words[i] != 0) {
            return static_cast<QubitSize>(i * kBitsPerWord + std::countr_zero(words[i]));
        }
    }

    return num_slots_;
}

bool InverseTableau::IsDeterministicMeasure(const QubitSize q, const Basis basis) const noexcept {
    return MeasurementPivot(q, basis) == num_slots_;
}

bool InverseTableau::IsDeterministicMeasureZ(const QubitId id) const {
    return IsDeterministicMeasure(ResolveQubit(id), Basis::kComputational);
}

bool InverseTableau::IsDeterministicMeasureX(const QubitId id) const {
    return IsDeterministicMeasure(ResolveQubit(id), Basis::kHadamard);
}

bool InverseTableau::RequiresPurification(const QubitSize q) const noexcept {
    const auto first_x{RowWords(kPauliComponents * q)};
    const auto second_x{RowWords(kPauliComponents * (std::size_t{capacity_} + q))};
    BitWord any_first_x{0};
    BitWord any_second_x{0};
    BitWord any_y_x{0};

    const auto num_words{RowStride(num_slots_)};
    for (std::size_t i{0}; i < num_words; ++i) {
        any_first_x |= first_x[i];
        any_second_x |= second_x[i];
        any_y_x |= first_x[i] ^ second_x[i];
        if (any_first_x != 0 && any_second_x != 0 && any_y_x != 0) {
            return true;
        }
    }

    return false;
}

bool InverseTableau::MeasureX(const QubitId id) {
    return Measure(ResolveQubit(id), Basis::kHadamard);
}

bool InverseTableau::MeasureZ(const QubitId id) {
    return Measure(ResolveQubit(id), Basis::kComputational);
}

bool InverseTableau::MeasureAndDiscardX(const QubitId id) {
    const auto outcome = MeasureX(id);
    Discard(id);
    return outcome;
}

bool InverseTableau::MeasureAndDiscardZ(const QubitId id) {
    const auto outcome = MeasureZ(id);
    Discard(id);
    return outcome;
}

bool InverseTableau::PostselectZ(const QubitId id, const bool outcome) {
    return Measure(ResolveQubit(id), Basis::kComputational, outcome);
}

bool InverseTableau::PostselectX(const QubitId id, const bool outcome) {
    return Measure(ResolveQubit(id), Basis::kHadamard, outcome);
}

void InverseTableau::ApplyH(const QubitId id) {
    const auto q{ResolveQubit(id)};
    assert(q < num_slots_);

    FlipBit(Flags(kSwapFlags), q);
}

void InverseTableau::MultiplyRow(const QubitSize dst, const std::size_t dst_basis,
                                 const QubitSize src, const std::size_t src_basis,
                                 const PhaseExponent correction) noexcept {
    const auto dst_signs{Flags(dst_basis)};
    const bool src_sign{GetBit(Flags(src_basis), src)};

    const auto stride{dst_signs.size()};
    PhaseExponent exponent{0};
    if (stride <= 3 && stride == RowStride(num_slots_)) {
        const auto dst_index{dst_basis * capacity_ + dst};
        const auto src_index{src_basis * capacity_ + src};
        const BitWordSpan words{words_.get(), NumWords(capacity_)};
        if (stride == 1) {
            exponent = MultiplyPacked<1>(words, dst_index, src_index);
        } else if (stride == 2) {
            exponent = MultiplyPacked<2>(words, dst_index, src_index);
        } else {
            exponent = MultiplyPacked<3>(words, dst_index, src_index);
        }

    } else {
        exponent = PhysicalGenerator(dst, dst_basis)
                       .XorWithPhase(PhysicalGenerator(src, src_basis), num_slots_);
    }
    assert(correction >= 0 && correction < 4);
    const auto phase{exponent + correction};
    assert(phase % 2 == 0);
    const bool negative_phase{(phase & 2) != 0};
    FlipBit(dst_signs, dst, src_sign != negative_phase);
}

void InverseTableau::ApplyPhase(const QubitSize q, const PhaseExponent phase_rule) noexcept {
    const auto z{PhysicalBasis(q, Basis::kComputational)};
    MultiplyRow(q, z ^ 1U, q, z, phase_rule);
}

void InverseTableau::ApplyS(const QubitId id) { ApplyPhase(ResolveQubit(id), 3); }

void InverseTableau::ApplySdg(const QubitId id) { ApplyPhase(ResolveQubit(id), 1); }

void InverseTableau::ApplySx(const QubitId id) {
    ApplyH(id);
    ApplyS(id);
    ApplyH(id);
}

void InverseTableau::ApplyI(const QubitId id) { static_cast<void>(ResolveQubit(id)); }

void InverseTableau::ApplyX(const QubitId id) {
    const auto q{ResolveQubit(id)};
    assert(q < num_slots_);

    FlipSign(q, Basis::kComputational);
}

void InverseTableau::ApplyZ(const QubitId id) {
    const auto q{ResolveQubit(id)};
    assert(q < num_slots_);

    FlipSign(q, Basis::kHadamard);
}

void InverseTableau::ApplyY(const QubitId id) {
    const auto q{ResolveQubit(id)};
    // We dont need to check swap flags so no need to look those up.
    // Equivalent to ApplyX(q); ApplyZ(q);
    FlipBit(Flags(0), q);
    FlipBit(Flags(1), q);
}

void InverseTableau::ApplyCx(const QubitId control, const QubitId target) {
    const auto [c, t]{ResolveQubits(control, target)};
    assert(c < num_slots_);
    assert(t < num_slots_);

    const auto control_z{PhysicalBasis(c, Basis::kComputational)};
    const auto target_z{PhysicalBasis(t, Basis::kComputational)};
    MultiplyRow(c, control_z ^ 1U, t, target_z ^ 1U, 0);
    MultiplyRow(t, target_z, c, control_z, 0);
}

void InverseTableau::ApplyCz(const QubitId c, const QubitId t) {
    static_cast<void>(ResolveQubit(c));
    static_cast<void>(ResolveQubit(t));
    ApplyH(t);
    ApplyCx(c, t);
    ApplyH(t);
}

void InverseTableau::ApplyCy(const QubitId c, const QubitId t) {
    static_cast<void>(ResolveQubit(c));
    static_cast<void>(ResolveQubit(t));
    ApplySdg(t);
    ApplyCx(c, t);
    ApplyS(t);
}

std::size_t InverseTableau::MemoryUsage() const noexcept {
    return sizeof(*this) + NumWords(capacity_) * sizeof(BitWord) +
           (id_mappings_ ? (id_map_capacity_ != 0 ? std::size_t{2} * id_map_capacity_ : capacity_) *
                               sizeof(std::uint32_t)
                         : 0);
}

void InverseTableau::Print() const {
    for (std::size_t j{0}; j < num_slots_; ++j) {
        std::cout << (j == 0 ? "\n    | " : "") << "x" << (j == num_slots_ - 1 ? " | " : " ");
    }

    for (std::size_t j{0}; j < num_slots_; ++j) {
        std::cout << "z" << (j == num_slots_ - 1 ? " |" : " ");
    }

    std::cout << " r |";

    for (const auto basis : {Basis::kHadamard, Basis::kComputational}) {
        const char* const label{basis == Basis::kHadamard ? "X" : "Z"};
        for (QubitSize generator_index{0}; generator_index < num_slots_; ++generator_index) {
            std::cout << "\n" << label << generator_index;
            if (GetBit(Flags(kPurificationFlags), generator_index)) {
                std::cout << " [p]";
            } else if (GetBit(Flags(kTombstoneFlags), generator_index)) {
                std::cout << " [†]";
            } else {
                std::cout << " [a]";
            }

            std::cout << ": | ";
            const auto row{
                kPauliComponents *
                    (PhysicalBasis(generator_index, basis) * capacity_ + generator_index),
            };
            for (std::size_t axis{0}; axis < kPauliComponents; ++axis) {
                const auto bits{RowWords(row + axis)};
                for (QubitSize j{0}; j < num_slots_; ++j) {
                    std::cout << ((bits[j / kBitsPerWord] >> (j % kBitsPerWord)) & 1U)
                              << (j == num_slots_ - 1 ? " | " : " ");
                }
            }

            std::cout << Sign(generator_index, basis) << " |";
        }
    }

    std::cout << '\n';
}

InverseTableau::GateInformation InverseTableau::GetGateInformation(UnaryGateFunction gate) {
    if (gate == &InverseTableau::ApplyX) {
        return {"X gate", "Applies the X gate", 1};
    }
    if (gate == &InverseTableau::ApplyY) {
        return {"Y gate", "Applies the Y gate", 1};
    }
    if (gate == &InverseTableau::ApplyZ) {
        return {"Z gate", "Applies the Z gate", 1};
    }
    if (gate == &InverseTableau::ApplyH) {
        return {"Hadamard gate", "Applies the Hadamard gate", 1};
    }
    if (gate == &InverseTableau::ApplySx) {
        return {"Sx gate", "Applies the Square Root X gate", 1};
    }
    if (gate == &InverseTableau::ApplyS) {
        return {"S gate", "Applies the S gate", 1};
    }
    if (gate == &InverseTableau::ApplySdg) {
        return {"S-dagger gate", "Applies the S-Dagger gate", 1};
    }
    if (gate == &InverseTableau::ApplyI) {
        return {"Identity gate", "Applies the Identity gate", 1};
    };
    throw std::range_error("Function is not a supported gate function");
}

InverseTableau::GateInformation InverseTableau::GetGateInformation(BinaryGateFunction gate) {
    if (gate == &InverseTableau::ApplyCx) {
        return {"Control-X gate", "Applies the Control-X gate", 2};
    }
    if (gate == &InverseTableau::ApplyCy) {
        return {"Control-Y gate", "Applies the Control-Y gate", 2};
    }
    if (gate == &InverseTableau::ApplyCz) {
        return {"Control-Z gate", "Applies the Control-Z gate", 2};
    };
    throw std::range_error("Function is not a supported gate function");
}

std::array<InverseTableau::UnaryGateFunction, 8> InverseTableau::SupportedUnaryGates() {
    return std::array<InverseTableau::UnaryGateFunction, 8>{
        &InverseTableau::ApplyX,   &InverseTableau::ApplyY,  &InverseTableau::ApplyZ,
        &InverseTableau::ApplyH,   &InverseTableau::ApplySx, &InverseTableau::ApplyS,
        &InverseTableau::ApplySdg, &InverseTableau::ApplyI,
    };
}

std::array<InverseTableau::BinaryGateFunction, 3> InverseTableau::SupportedBinaryGates() {
    return std::array<InverseTableau::BinaryGateFunction, 3>{
        &InverseTableau::ApplyCx,
        &InverseTableau::ApplyCy,
        &InverseTableau::ApplyCz,
    };
}

}  // namespace stabaal::detail
