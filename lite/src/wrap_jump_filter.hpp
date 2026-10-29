#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace iTFS {

// Dual-frequency phase unwrapping now and then picks the wrong F1 (100 MHz)
// period for a small blob of pixels in a single frame: those pixels read one
// period, depth_f1_max_m (1.499 m), closer than they did the frame before.
// ALICE M2 2026-10-29 (two LITE-3, capture_mode 49, robot at rest): 18 of 18
// one-frame blobs were 1.48..1.51 m closer along the ray than the same pixels
// before and after. Floor 2 m away pulled in that much sits 0.17..0.6 m up
// along the ray and is marked as an obstacle.
//
// 1. A pixel is dropped when it came one period (+- tolerance) closer since
//    the previous frame.
// 2. The rest of such a blob goes with it: a pixel with at least two dropped
//    neighbours (8-connected) at its range (+- tolerance) that also came more
//    than min_approach closer, or had no previous reading. In the bag above
//    these were pixels without a previous reading and the outermost lens
//    columns, where the jump measured 1.32..1.38 m. Repeated max_grow times.
// The previous range is always the raw reading, so no pixel is dropped two
// frames in a row: something really appearing one period closer (an edge
// sweeping across) is late by one frame.
class WrapJumpFilter {
  public:
    void configure(int rows, int cols, float period_m, float tolerance_m, double max_gap_s,
                   float min_approach_m = 1.0f, int max_grow = 3) {
        rows_ = rows;
        cols_ = cols;
        prev_.assign(static_cast<std::size_t>(rows) * cols, 0.0f);
        period_ = period_m;
        tolerance_ = tolerance_m;
        max_gap_s_ = max_gap_s;
        min_approach_ = min_approach_m;
        max_grow_ = max_grow;
        last_stamp_s_ = -1.0;
    }

    bool configured() const { return !prev_.empty(); }

    // range: ray length per pixel, row-major rows x cols, <= 0 for no reading.
    // drop: set to 1 for pixels to leave out. Returns the number dropped.
    std::size_t apply(double stamp_s, const float *range, uint8_t *drop) {
        // Remembered ranges older than max_gap_s (frames not converted) are
        // too old to compare against.
        if (last_stamp_s_ < 0.0 || stamp_s - last_stamp_s_ > max_gap_s_ || stamp_s < last_stamp_s_) {
            std::fill(prev_.begin(), prev_.end(), 0.0f);
        }
        last_stamp_s_ = stamp_s;
        const std::size_t n = prev_.size();
        std::size_t dropped = 0;
        for (std::size_t i = 0; i < n; ++i) {
            drop[i] = range[i] > 0.0f && prev_[i] > 0.0f &&
                      std::fabs((prev_[i] - range[i]) - period_) <= tolerance_;
            dropped += drop[i];
        }
        for (int pass = 0; dropped > 0 && pass < max_grow_; ++pass) {
            std::size_t grown = 0;
            grow_.assign(drop, drop + n);
            for (int r = 0; r < rows_; ++r) {
                for (int c = 0; c < cols_; ++c) {
                    const std::size_t i = static_cast<std::size_t>(r) * cols_ + c;
                    if (drop[i] || range[i] <= 0.0f ||
                        (prev_[i] > 0.0f && prev_[i] - range[i] <= min_approach_)) {
                        continue;
                    }
                    int near = 0;
                    for (int dr = -1; dr <= 1; ++dr) {
                        for (int dc = -1; dc <= 1; ++dc) {
                            const int rr = r + dr, cc = c + dc;
                            if ((dr || dc) && rr >= 0 && rr < rows_ && cc >= 0 && cc < cols_) {
                                const std::size_t j = static_cast<std::size_t>(rr) * cols_ + cc;
                                near += drop[j] && std::fabs(range[j] - range[i]) <= tolerance_;
                            }
                        }
                    }
                    if (near >= 2) {
                        grow_[i] = 1;
                        ++grown;
                    }
                }
            }
            if (grown == 0) {
                break;
            }
            std::copy(grow_.begin(), grow_.end(), drop);
            dropped += grown;
        }
        std::copy(range, range + n, prev_.begin());
        return dropped;
    }

  private:
    int rows_ = 0;
    int cols_ = 0;
    std::vector<float> prev_;
    std::vector<uint8_t> grow_;
    float period_ = 0.0f;
    float tolerance_ = 0.0f;
    double max_gap_s_ = 0.0;
    float min_approach_ = 1.0f;
    int max_grow_ = 3;
    double last_stamp_s_ = -1.0;
};

}  // namespace iTFS
