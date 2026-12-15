#pragma once

#include "bucket_scale.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace eikonal::detail {

template <bool CanDecrease> struct BucketLinks {};

template <> struct BucketLinks<true> {
    std::vector<int> previous;
    std::vector<std::uint32_t> keys;
};

// Rekeying is compiled only for calculations whose initial seeds can be overtaken.
// Ordinary marching keeps the original singly linked queue and its memory cost.
template <bool CanDecrease> class BucketQueue {
public:
    static constexpr bool kSupportsDecrease = CanDecrease;

    explicit BucketQueue(std::size_t cell_count) : next_(cell_count, -1) {
        if constexpr (CanDecrease) {
            links_.previous.resize(cell_count, -1);
            links_.keys.resize(cell_count, kAbsent);
        }
    }

    [[nodiscard]] bool empty() const {
        return size_ == 0;
    }

    void push(float time, int index) {
        const float scaled = time * kBucketTimeKeyScale;
        if constexpr (CanDecrease) {
            if (!(scaled >= 0.0F) || !std::isfinite(scaled) ||
                scaled >= static_cast<float>(kMaximumBucketHeadCount - kHeadGrowth)) {
                throw std::overflow_error("Bucket key range exceeds the supported limit");
            }
        }
        const std::size_t key = static_cast<std::size_t>(scaled) + 1U;
        if (key >= heads_.size()) {
            if (key >= kMaximumBucketHeadCount) [[unlikely]] {
                throw std::overflow_error("Bucket key range exceeds the supported limit");
            }
            heads_.resize(key + kHeadGrowth, -1);
        }
        if constexpr (CanDecrease) {
            if (links_.keys[index] != kAbsent) {
                unlink(index);
            } else {
                ++size_;
            }
            links_.keys[index] = static_cast<std::uint32_t>(key);
            links_.previous[index] = -1;
            if (heads_[key] >= 0) {
                links_.previous[heads_[key]] = index;
            }
            current_key_ = std::min(current_key_, key);
        }
        next_[index] = heads_[key];
        heads_[key] = index;
        if constexpr (!CanDecrease) {
            ++size_;
        }
    }

    [[nodiscard]] int pop_min() {
        while (current_key_ < heads_.size() && heads_[current_key_] < 0) {
            ++current_key_;
        }
        const int index = heads_[current_key_];
        if constexpr (CanDecrease) {
            unlink(index);
            links_.keys[index] = kAbsent;
        } else {
            heads_[current_key_] = next_[index];
            next_[index] = -1;
        }
        --size_;
        return index;
    }

private:
    void unlink(int index) {
        if (links_.previous[index] >= 0) {
            next_[links_.previous[index]] = next_[index];
        } else {
            heads_[links_.keys[index]] = next_[index];
        }
        if (next_[index] >= 0) {
            links_.previous[next_[index]] = links_.previous[index];
        }
    }

    static constexpr std::size_t kHeadGrowth = 4096;
    static constexpr std::uint32_t kAbsent = std::numeric_limits<std::uint32_t>::max();
    std::vector<int> heads_;
    std::vector<int> next_;
    [[no_unique_address]] BucketLinks<CanDecrease> links_;
    std::size_t current_key_ = 0;
    std::size_t size_ = 0;
};

} // namespace eikonal::detail
