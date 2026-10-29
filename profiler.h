
#ifndef LBM_PROFILER_H
#define LBM_PROFILER_H

#include <array>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>
#include <algorithm>

class LBMProfiler {
public:
    using Clock = std::chrono::steady_clock;
    using TimePoint = Clock::time_point;

    enum Stage {
        FEQ,
        COLLISION,
        STREAMING,
        BOUNDARY,
        MACROSCOPIC,
        STREAMLINE,
        STAGE_COUNT
    };

private:
    static constexpr const char* names[STAGE_COUNT] = {
        "compute_feq",
        "collision_step",
        "streaming_step",
        "boundary_conditions",
        "compute_macroscopic_values",
        "streamline_calculations"
    };

    struct Statistics {
        double total_ms = 0.0;
        double min_ms = 1e100;
        double max_ms = 0.0;
        unsigned long long calls = 0;

        void add(double ms) {
            total_ms += ms;
            min_ms = std::min(min_ms, ms);
            max_ms = std::max(max_ms, ms);
            ++calls;
        }
    };

    std::array<Statistics, STAGE_COUNT> stats{};

    // One row per simulation iteration
    std::vector<std::array<double, STAGE_COUNT>> history;

    unsigned long long iterations = 0;

public:
    void reserve(unsigned long long n) {
        history.reserve(static_cast<std::size_t>(n));
    }

    TimePoint start() const {
        return Clock::now();
    }

    double elapsed_ms(TimePoint t0) const {
        return std::chrono::duration<double, std::milli>(
            Clock::now() - t0
        ).count();
    }

    void add(Stage stage, double ms) {
        stats[stage].add(ms);
    }

    void finish_iteration(
        const std::array<double, STAGE_COUNT>& times
    ) {
        history.push_back(times);
        ++iterations;
    }

    void save(const std::string& directory = ".") const {
        // Summary file
        std::ofstream summary(
            directory + "/profile_summary.csv"
        );

        summary << "function,calls,total_ms,average_ms,"
                   "min_ms,max_ms,percent_total\n";

        double total = 0.0;

        for (const auto& s : stats) {
            total += s.total_ms;
        }

        summary << std::fixed << std::setprecision(6);

        for (int i = 0; i < STAGE_COUNT; ++i) {
            const auto& s = stats[i];

            summary << names[i] << ','
                    << s.calls << ','
                    << s.total_ms << ','
                    << (s.calls ? s.total_ms / s.calls : 0.0) << ','
                    << (s.calls ? s.min_ms : 0.0) << ','
                    << s.max_ms << ','
                    << (total > 0.0 ? 100.0 * s.total_ms / total : 0.0)
                    << '\n';
        }

        summary << "TOTAL," << iterations << ','
                << total << ','
                << (iterations ? total / iterations : 0.0)
                << ",,,100.0\n";

        // Per-iteration file
        std::ofstream details(
            directory + "/profile_iterations.csv"
        );

        details << "iteration";

        for (const char* name : names) {
            details << ',' << name << "_ms";
        }

        details << ",total_ms\n";
        details << std::fixed << std::setprecision(6);

        for (std::size_t i = 0; i < history.size(); ++i) {
            double sum = 0.0;

            details << i + 1;

            for (double ms : history[i]) {
                details << ',' << ms;
                sum += ms;
            }

            details << ',' << sum << '\n';
        }
    }
};

constexpr const char* LBMProfiler::names[LBMProfiler::STAGE_COUNT];

#endif
