#include "stabaal/detail/qubit_ids.hpp"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <span>
#include <stdexcept>
#include <utility>

#include "stabaal/types.hpp"

namespace stabaal::detail {

QubitIds QubitIds::Clone(const QubitSize slots) const {
    QubitIds copy{highest_version_};
    if (!entries_) return copy;

    copy.mapped_count_ = mapped_count_;
    copy.capacity_ = Mapped() ? mapped_count_ : slots;
    copy.first_free_ = first_free_;
    copy.entries_ = std::make_unique_for_overwrite<std::uint32_t[]>(copy.EntryCount());
    std::copy_n(entries_.get(), copy.EntryCount(), copy.entries_.get());
    return copy;
}

void QubitIds::AllocateVersions(const Slots slots, const QubitSize capacity) {
    auto versions{std::make_unique_for_overwrite<std::uint32_t[]>(capacity)};
    for (QubitSize q{0}; q < slots.count; ++q) {
        versions[q] = highest_version_ + static_cast<std::uint32_t>(!slots.Active(q));
    }
    entries_ = std::move(versions);
    capacity_ = capacity;
}

void QubitIds::GrowVersions(const QubitSize capacity) {
    if (!entries_ || Mapped()) return;
    assert(capacity > capacity_);
    auto versions{std::make_unique_for_overwrite<std::uint32_t[]>(capacity)};
    std::copy_n(entries_.get(), capacity_, versions.get());
    entries_ = std::move(versions);
    capacity_ = capacity;
}

void QubitIds::Map(const Slots slots) {
    if (Mapped()) return;
    assert(slots.count > 0);

    QubitIds mapped{highest_version_};
    mapped.mapped_count_ = slots.count;
    mapped.capacity_ = slots.count;
    mapped.entries_ = std::make_unique_for_overwrite<std::uint32_t[]>(mapped.EntryCount());
    for (QubitSize q{0}; q < slots.count; ++q) {
        auto version{entries_ ? Version(q) : highest_version_};
        if (slots.Active(q)) {
            mapped.SlotOrNext(q) = q;
        } else {
            version |= 1U;
            mapped.SlotOrNext(q) = mapped.first_free_;
            if (version != kRetired) mapped.first_free_ = q;
        }
        mapped.Version(q) = version;
    }
    *this = std::move(mapped);
}

void QubitIds::GrowMap() {
    if (mapped_count_ == kNoId) throw std::length_error{"Qubit id slots exhausted"};

    const auto growth{std::max(capacity_ / 4, QubitSize{1})};
    const auto capacity{capacity_ + std::min(growth, kNoId - capacity_)};
    auto entries{std::make_unique_for_overwrite<std::uint32_t[]>(std::size_t{2} * capacity)};
    std::copy_n(entries_.get(), EntryCount(), entries.get());
    entries_ = std::move(entries);
    capacity_ = capacity;
}

QubitId QubitIds::Acquire(const QubitSize slot, const bool reuse) noexcept {
    QubitSize index{slot};
    auto version{highest_version_};
    if (Mapped()) {
        // Once slots can move, logical IDs and physical slots have separate free lists.
        if (first_free_ == kNoId) {
            assert(mapped_count_ < capacity_);
            index = mapped_count_++;
        } else {
            index = first_free_;
            first_free_ = SlotOrNext(index);
            assert(Version(index) != kRetired);
            version = Version(index) + 1;
        }
        SlotOrNext(index) = slot;
    } else if (reuse) {
        assert(entries_ && Version(index) != kRetired);
        version = Version(index) + 1;
    }
    if (entries_) Version(index) = version;
    highest_version_ = std::max(highest_version_, version);
    return (QubitId{version} << 32U) | index;
}

void QubitIds::Relocate(const std::span<const QubitSize> relocation) noexcept {
    assert(Mapped());
    for (QubitSize index{0}; index < mapped_count_; ++index) {
        if ((Version(index) & 1U) == 0) {
            auto& slot{SlotOrNext(index)};
            slot = relocation[slot];
        }
    }
}

bool QubitIds::ResetIfPossible() noexcept {
    // At the last even version we must retain the map to avoid reviving stale IDs.
    if (highest_version_ == kLastVersion) return false;
    *this = QubitIds{highest_version_ + 2};
    return true;
}

}  // namespace stabaal::detail
