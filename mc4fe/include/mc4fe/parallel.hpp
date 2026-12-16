// Parallel Monte Carlo with reproducible, non-overlapping MRG32k3a streams.
// The book's advice (Section 2.1.5) is to split one long-period generator into widely separated
// substreams rather than seed generators independently; MRG32k3a jump-ahead makes that O(1) per thread.
#pragma once

#include <algorithm>
#include <cstddef>
#include <thread>
#include <vector>

#include "rng.hpp"
#include "stats.hpp"

namespace mc4fe {

/// Run `n` replications of sample(gen) across `threads` workers. Worker t uses stream t of `base`,
/// so the result is identical for a fixed thread count regardless of scheduling.
template <class Sample>
[[nodiscard]] Estimate parallel_estimate(std::size_t n, Sample&& sample, Mrg32k3a base = Mrg32k3a{12345},
                                         unsigned threads = std::max(1u, std::thread::hardware_concurrency())) {
    std::vector<RunningStats> partial(threads);
    {
        std::vector<std::jthread> pool;
        pool.reserve(threads);
        for (unsigned t = 0; t < threads; ++t) {
            pool.emplace_back([&, t] {
                Mrg32k3a g = base.stream(t);
                const std::size_t lo = n * t / threads, hi = n * (t + 1) / threads;
                for (std::size_t i = lo; i < hi; ++i) partial[t].add(sample(g));
            });
        }
    }  // jthreads join here
    RunningStats total;
    for (const auto& p : partial) total.merge(p);
    return total.estimate();
}

}  // namespace mc4fe
