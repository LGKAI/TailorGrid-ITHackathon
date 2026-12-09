#include "gls_engine.hpp"

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: solver <input.json> <output.json> [time_limit_sec=15.0]\n";
        return 2;
    }
    double time_limit = (argc >= 4) ? std::stod(argv[3]) : 15.0;
    auto t_start = std::chrono::steady_clock::now();

    try {
        auto in_json = mjson::parse(gls_engine::read_file(argv[1]));
        double L = in_json.at("L").num;
        double W = in_json.at("W").num;
        unsigned int hw = std::max(1u, std::thread::hardware_concurrency());
        size_t max_threads = std::min(static_cast<size_t>(hw), static_cast<size_t>(6));

        auto res = gls_engine::solve_from_json(in_json, time_limit, max_threads, t_start);
        gls_engine::write_solution_json(argv[2], res);

        double total_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start).count();
        double util = (res.best_n * res.set_area) / (L * W);
        std::cerr << "Solved n=" << res.best_n << " / ub=" << res.n_ub
                  << " | util=" << std::fixed << std::setprecision(2) << (util * 100.0) << "%"
                  << " | time=" << std::setprecision(3) << total_sec << "s\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "Solver error: " << e.what() << "\n";
        return 1;
    }
}
