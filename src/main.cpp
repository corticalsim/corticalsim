#include "system.hpp"

System* s1;

int main(int argc, char* argv[])
{
    std::cout << std::fixed;
    std::cout << std::setprecision(3);
    time_t start_time = time(nullptr);

    s1 = new System(argv[1]);

    // run the simulation (else show the mesh statistics)
    s1->run(s1->p.stop_time, s1->p.output_dir, s1->p.movie_dir);

    if (s1->p.show_output == 1)
    {
        std::cout << "corticalSim v" << PROGRAM_VERSION << std::endl;
        std::cout << "Total running time: " << static_cast<int>(time(nullptr)) - start_time << " seconds.\n";
        std::cout << "stochastic events: " << s1->total_s_event_count
                  << ", deterministic events: " << s1->total_valid_d_event_count << ".\n";
#ifndef CROSS_SEV
        std::cout << "No severing at corners possible. If desired, #define CROSS_SEV.\n";
#endif
    }

    delete s1;
    return 0;
}
