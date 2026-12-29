#ifndef STABAAL_DETAIL_QUBIT_IDS_HPP
#define STABAAL_DETAIL_QUBIT_IDS_HPP

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>

#include "stabaal/types.hpp"

namespace stabaal::detail {

/**
 * Stable IDs pack a version above a 32-bit index.
 * A valid ID must have an even version that matches the current version for its index.
 * Discard makes a version odd, and reuse advances it to the next even version.
 *
 * Initially all slots share one version. The first reuse allocates a version
 * per slot. Only compaction or version exhaustion requires a full ID-to-slot map.
 */
class QubitIds {
   public:
    struct Slots {
        QubitSize count;
        ConstBitWordSpan tombstones;
        ConstBitWordSpan purification;

        [[nodiscard]] bool Active(QubitSize slot) const noexcept {
            const auto word{slot / kBitsPerWord};
            const auto inactive{tombstones[word] | purification[word]};
            return ((inactive >> (slot % kBitsPerWord)) & 1U) == 0;
        }
    };

    explicit QubitIds(std::uint32_t version = 0) noexcept : highest_version_{version} {
        assert((version & 1U) == 0);
    }

    /** With no table and version zero, each valid ID is its physical slot. */
    [[nodiscard]] bool IsInitial() const noexcept {
        return capacity_ == 0 && highest_version_ == 0;
    }

    [[nodiscard]] QubitSize Resolve(QubitId id, Slots slots) const {
        const auto index{static_cast<QubitSize>(id)};
        const auto version{VersionOf(id)};
        if (!entries_) {
            if (index < slots.count && version == highest_version_ && slots.Active(index)) {
                return index;
            }
        } else {
            const auto count{Mapped() ? mapped_count_ : slots.count};
            if (index < count && (version & 1U) == 0 && Version(index) == version) {
                return Mapped() ? SlotOrNext(index) : index;
            }
        }
        throw std::out_of_range{"Qubit id is not active"};
    }

    /** Reserve all ID storage before changing the tableau's slot count. */
    void PrepareAdd(Slots slots, QubitSize capacity, bool reuse) {
        if (Mapped() && first_free_ == kNoId && mapped_count_ == capacity_) {
            GrowMap();
        } else if (reuse && !entries_) {
            AllocateVersions(slots, capacity);
        }
    }

    /** Grow per-slot versions with the tableau. A full ID map grows independently. */
    void GrowVersions(QubitSize capacity);

    /** Issue an ID using storage reserved by PrepareAdd. */
    [[nodiscard]] QubitId Acquire(QubitSize slot, bool reuse) noexcept;

    /** Release a valid ID and return its physical slot for the tableau to hide or reuse. */
    [[nodiscard]] QubitSize Release(QubitId id, Slots slots) {
        const auto slot{Resolve(id, slots)};
        // The last even version must never be reused, even without a version array.
        if (VersionOf(id) == kLastVersion && !Mapped()) [[unlikely]] {
            Map(slots);
        }
        if (!entries_) return slot;

        const auto index{static_cast<QubitSize>(id)};
        const auto version{++Version(index)};
        if (Mapped() && version != kRetired) {
            SlotOrNext(index) = first_free_;
            first_free_ = index;
        }
        return slot;
    }

    /** Capture the current ID-to-slot correspondence before moving slots. */
    void Map(Slots slots);
    void Relocate(std::span<const QubitSize> relocation) noexcept;

    /** Start a new shared version when the tableau becomes empty, if one is available. */
    [[nodiscard]] bool ResetIfPossible() noexcept;

    /** Copy live storage without retaining spare capacity. */
    [[nodiscard]] QubitIds Clone(QubitSize slots) const;
    [[nodiscard]] std::size_t MemoryUsage() const noexcept {
        return EntryCount() * sizeof(std::uint32_t);
    }

   private:
    static constexpr QubitSize kNoId{std::numeric_limits<QubitSize>::max()};
    static constexpr std::uint32_t kRetired{std::numeric_limits<std::uint32_t>::max()};
    static constexpr std::uint32_t kLastVersion{kRetired - 1};

    QubitSize mapped_count_{0};  // Zero until logical and physical slots can differ.
    QubitSize first_free_{kNoId};
    QubitSize capacity_{0};  // Number of entries, each one or two words wide.
    std::uint32_t highest_version_{0};
    std::unique_ptr<std::uint32_t[]> entries_;

    [[nodiscard]] static std::uint32_t VersionOf(QubitId id) noexcept {
        return static_cast<std::uint32_t>(id >> 32U);
    }
    [[nodiscard]] bool Mapped() const noexcept { return mapped_count_ != 0; }
    [[nodiscard]] std::size_t EntryCount() const noexcept {
        return Mapped() ? std::size_t{2} * capacity_ : capacity_;
    }

    // A mapped entry stores [physical slot or free-list link, version].
    [[nodiscard]] std::size_t VersionOffset(QubitSize index) const noexcept {
        return Mapped() ? std::size_t{2} * index + 1 : index;
    }
    [[nodiscard]] std::uint32_t Version(QubitSize index) const noexcept {
        return entries_[VersionOffset(index)];
    }
    [[nodiscard]] std::uint32_t& Version(QubitSize index) noexcept {
        return entries_[VersionOffset(index)];
    }
    [[nodiscard]] QubitSize SlotOrNext(QubitSize index) const noexcept {
        return entries_[std::size_t{2} * index];
    }
    [[nodiscard]] QubitSize& SlotOrNext(QubitSize index) noexcept {
        return entries_[std::size_t{2} * index];
    }

    void AllocateVersions(Slots slots, QubitSize capacity);
    void GrowMap();
};

}  // namespace stabaal::detail

#endif
