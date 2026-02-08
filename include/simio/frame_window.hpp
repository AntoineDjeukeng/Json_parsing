#pragma once

#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>

namespace simio {

// Fixed-capacity ring buffer that stores the last N frames.
// Invariants:
// - head_ points to oldest element when size_ > 0
// - logical index i maps to physical (head_ + i) % cap_
template <class Frame>
class FrameWindow {
public:
    explicit FrameWindow(size_t capacity)
        : cap_(capacity),
          buf_(capacity),
          head_(0),
          size_(0),
          first_id_(0),
          next_id_(0) {
        if (capacity == 0) {
            throw std::invalid_argument("FrameWindow capacity must be > 0");
        }
    }

    size_t size() const { return size_; }
    size_t capacity() const { return cap_; }
    bool empty() const { return size_ == 0; }
    bool full() const { return size_ == cap_; }

    Frame& at(size_t i) {
        return const_cast<Frame&>(static_cast<const FrameWindow*>(this)->at(i));
    }

    const Frame& at(size_t i) const {
        if (i >= size_) {
            throw std::out_of_range("FrameWindow::at index out of range");
        }
        return buf_[phys_index(i)];
    }

    Frame& oldest() {
        return const_cast<Frame&>(static_cast<const FrameWindow*>(this)->oldest());
    }

    const Frame& oldest() const {
        if (empty()) {
            throw std::out_of_range("FrameWindow::oldest on empty window");
        }
        return buf_[head_];
    }

    Frame& newest() {
        return const_cast<Frame&>(static_cast<const FrameWindow*>(this)->newest());
    }

    const Frame& newest() const {
        if (empty()) {
            throw std::out_of_range("FrameWindow::newest on empty window");
        }
        return buf_[phys_index(size_ - 1)];
    }

    void push(const Frame& f) { write_slot(f); }
    void push(Frame&& f) { write_slot(std::move(f)); }

    template <class... Args>
    Frame& emplace(Args&&... args) {
        Frame& slot = emplace();
        slot = Frame(std::forward<Args>(args)...);
        return slot;
    }

    Frame& emplace() {
        return advance_and_get_slot();
    }

    void drop_oldest(size_t k = 1) {
        if (k == 0 || empty()) {
            return;
        }
        size_t drop = (k > size_) ? size_ : k;
        head_ = (head_ + drop) % cap_;
        size_ -= drop;
        first_id_ += static_cast<uint64_t>(drop);
        if (size_ == 0) {
            head_ = 0;
        }
    }

    uint64_t oldest_id() const {
        if (empty()) {
            throw std::out_of_range("FrameWindow::oldest_id on empty window");
        }
        return first_id_;
    }

    uint64_t newest_id() const {
        if (empty()) {
            throw std::out_of_range("FrameWindow::newest_id on empty window");
        }
        return first_id_ + static_cast<uint64_t>(size_ - 1);
    }

    uint64_t next_id() const { return next_id_; }

    bool contains_id(uint64_t id) const {
        if (empty()) {
            return false;
        }
        return id >= first_id_ && id < first_id_ + static_cast<uint64_t>(size_);
    }

    Frame& by_id(uint64_t id) {
        return const_cast<Frame&>(static_cast<const FrameWindow*>(this)->by_id(id));
    }

    const Frame& by_id(uint64_t id) const {
        if (!contains_id(id)) {
            throw std::out_of_range("FrameWindow::by_id id not in window");
        }
        size_t logical = static_cast<size_t>(id - first_id_);
        return at(logical);
    }

private:
    size_t phys_index(size_t logical) const {
        return (head_ + logical) % cap_;
    }

    template <class T>
    Frame& write_slot(T&& value) {
        if (!full()) {
            size_t idx = phys_index(size_);
            buf_[idx] = std::forward<T>(value);
            ++size_;
        } else {
            buf_[head_] = std::forward<T>(value);
            head_ = (head_ + 1) % cap_;
            ++first_id_;
        }
        ++next_id_;
        return buf_[phys_index(size_ - 1)];
    }

    Frame& advance_and_get_slot() {
        size_t idx;
        if (!full()) {
            idx = phys_index(size_);
            ++size_;
        } else {
            idx = head_;
            head_ = (head_ + 1) % cap_;
            ++first_id_;
        }
        ++next_id_;
        return buf_[idx];
    }

    size_t cap_;
    std::vector<Frame> buf_;
    size_t head_;
    size_t size_;
    uint64_t first_id_;
    uint64_t next_id_;
};

}  // namespace simio
