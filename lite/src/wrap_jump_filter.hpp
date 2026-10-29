#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace iTFS {

// Per-pixel cleanup of an organized point cloud before it is published.
//
// Dual-frequency phase unwrapping now and then picks the wrong F1 (100 MHz)
// period for a small blob of pixels in a single frame: those pixels read one
// period, depth_f1_max_m (1.499 m), closer than they did the frame before.
// ALICE M2 2026-10-29 (two LITE-3, capture_mode 49, robot at rest): 18 of 18
// one-frame blobs were 1.48..1.51 m closer along the ray than the same pixels
// before and after. Floor 2 m away pulled in that much sits 0.17..0.6 m up
// along the ray and is marked as an obstacle. The same recording also had
// smaller one-frame jumps (0.1..0.7 m, mostly at edges and weak pixels; one
// 0.21 m blob 20 cm in front of the robot) and isolated single pixels.
//
// 1. Jump: a pixel is dropped when it came one F1 period (+- tolerance) closer
//    since the previous frame (wrap), or, with spike_m > 0, more than spike_m
//    closer (any one-frame jump).
// 2. The rest of such a blob goes with it: a pixel with at least two dropped
//    neighbours (8-connected) at its range (+- tolerance) that also came closer
//    (more than spike_m, or than min_approach without spike_m) or had no
//    previous reading. In the bag above these were pixels without a previous
//    reading and the outermost lens columns, where the wrap jump measured
//    1.32..1.38 m. Repeated max_grow times.
// 3. Isolated: with drop_isolated, a pixel none of whose 4 neighbours is kept
//    (the dust filter the LITE firmware does not implement).
// The previous range is always the raw reading, so no pixel is dropped for a
// jump two frames in a row: something really appearing that much closer is
// late by one frame (33 ms at 30 Hz); approaching it gradually is never held.
class WrapJumpFilter {
  public:
    struct Dropped {
        std::size_t jump = 0;
        std::size_t isolated = 0;
    };

    void configure(int rows, int cols, float period_m, float tolerance_m, double max_gap_s,
                   float spike_m = 0.0f, bool drop_isolated = false,
                   float min_approach_m = 1.0f, int max_grow = 3) {
        rows_ = rows;
        cols_ = cols;
        prev_.assign(static_cast<std::size_t>(rows) * cols, 0.0f);
        period_ = period_m;
        tolerance_ = tolerance_m;
        max_gap_s_ = max_gap_s;
        spike_ = spike_m;
        drop_isolated_ = drop_isolated;
        min_approach_ = min_approach_m;
        max_grow_ = max_grow;
        last_stamp_s_ = -1.0;
    }

    bool configured() const { return !prev_.empty(); }

    // range: ray length per pixel, row-major rows x cols, <= 0 for no reading.
    // wrap: test the F1 period (dual frequency only). drop: set to 1 for
    // pixels to leave out.
    Dropped apply(double stamp_s, const float *range, bool wrap, uint8_t *drop) {
        // Remembered ranges older than max_gap_s (frames not converted) are
        // too old to compare against.
        if (last_stamp_s_ < 0.0 || stamp_s - last_stamp_s_ > max_gap_s_ || stamp_s < last_stamp_s_) {
            std::fill(prev_.begin(), prev_.end(), 0.0f);
        }
        last_stamp_s_ = stamp_s;
        const std::size_t n = prev_.size();
        Dropped dropped;
        for (std::size_t i = 0; i < n; ++i) {
            const bool both = range[i] > 0.0f && prev_[i] > 0.0f;
            const float closer = prev_[i] - range[i];
            drop[i] = both && ((wrap && std::fabs(closer - period_) <= tolerance_) ||
                               (spike_ > 0.0f && closer > spike_));
            dropped.jump += drop[i];
        }
        const float approach = spike_ > 0.0f ? spike_ : min_approach_;
        for (int pass = 0; dropped.jump > 0 && pass < max_grow_; ++pass) {
            std::size_t grown = 0;
            grow_.assign(drop, drop + n);
            for (int r = 0; r < rows_; ++r) {
                for (int c = 0; c < cols_; ++c) {
                    const std::size_t i = index(r, c);
                    if (drop[i] || range[i] <= 0.0f ||
                        (prev_[i] > 0.0f && prev_[i] - range[i] <= approach)) {
                        continue;
                    }
                    int near = 0;
                    for (int dr = -1; dr <= 1; ++dr) {
                        for (int dc = -1; dc <= 1; ++dc) {
                            const int rr = r + dr, cc = c + dc;
                            if ((dr || dc) && rr >= 0 && rr < rows_ && cc >= 0 && cc < cols_) {
                                const std::size_t j = index(rr, cc);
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
            dropped.jump += grown;
        }
        if (drop_isolated_) {
            auto kept = [&](int r, int c) {
                const std::size_t j = index(r, c);
                return range[j] > 0.0f && !drop[j];
            };
            grow_.assign(drop, drop + n);
            for (int r = 0; r < rows_; ++r) {
                for (int c = 0; c < cols_; ++c) {
                    if (!kept(r, c)) {
                        continue;
                    }
                    const bool alone = !(r > 0 && kept(r - 1, c)) && !(r + 1 < rows_ && kept(r + 1, c)) &&
                                       !(c > 0 && kept(r, c - 1)) && !(c + 1 < cols_ && kept(r, c + 1));
                    if (alone) {
                        grow_[index(r, c)] = 1;
                        ++dropped.isolated;
                    }
                }
            }
            std::copy(grow_.begin(), grow_.end(), drop);
        }
        std::copy(range, range + n, prev_.begin());
        return dropped;
    }

  private:
    std::size_t index(int r, int c) const { return static_cast<std::size_t>(r) * cols_ + c; }

    int rows_ = 0;
    int cols_ = 0;
    std::vector<float> prev_;
    std::vector<uint8_t> grow_;
    float period_ = 0.0f;
    float tolerance_ = 0.0f;
    double max_gap_s_ = 0.0;
    float spike_ = 0.0f;
    bool drop_isolated_ = false;
    float min_approach_ = 1.0f;
    int max_grow_ = 3;
    double last_stamp_s_ = -1.0;
};

}  // namespace iTFS
