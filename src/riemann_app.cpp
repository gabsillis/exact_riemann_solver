#include <getopt.h>
#include <fstream>
#include <iostream>
#include <format>
#include <memory>
#include <vector>

#include "riemann_euler_1d.hpp"

static option long_options[] = {
    {"help", no_argument, 0, 'h'},
    {"time", optional_argument, 0, 't'},
    {"ordering", optional_argument, 0, 0},
    {"xmin", optional_argument, 0, 0},
    {"xmax", optional_argument, 0, 0},
    {"xjump", optional_argument, 0, 0},
    {0, 0, 0, 0}
};

using namespace riemann::euler;

enum class OUTPUT_ORDERING{
    // output the state for each point 
    // rho1, u1, p1, rho2, u2, p2, ...
    BY_POINT,
    // for each state variable, list all the values 
    // rho1, rho2, ..., u1, u2, ..., p1, p2, ...
    BY_VDIM,
};

int main(int argc, char **argv){

    // configurable options
    std::optional<double> set_time = std::nullopt;
    OUTPUT_ORDERING ordering = OUTPUT_ORDERING::BY_POINT;
    double xmin = 0.0;
    double xmax = 1.0;
    double xjump = 0.5;

    int opt, option_index;
    while((opt = getopt_long(argc, argv, "ht:", long_options, &option_index)) != -1) {
        switch(opt) {
            case 'h':
                std::cout << std::format("usage: {} [OPTIONS] [FILE]\n\n", argv[0]);
                std::cout << std::format("-{:2}, --{:18}: {:64s}\n", "h", "help",
                        "Print this help message and exit");
                std::cout << std::format("-{:2}, --{:18}: {:64s}\n", "t", "time",
                        "Fix the time coordinate and vary over x as input");
                return 0;

            case 't':
                // ignore the equals sign
                set_time = std::atof(optarg + 1);
                break;

            case 0:
                // long option without short option
                auto option_name = std::string{long_options[option_index].name};
                if(option_name == "ordering"){
                    // ignore the equals sign
                    std::string_view option_value{optarg + 1};
                    if(option_value == "by-point")
                        ordering = OUTPUT_ORDERING::BY_POINT;
                    if(option_value == "by-vdim")
                        ordering = OUTPUT_ORDERING::BY_VDIM;
                } else if (option_name == "xmin")
                    // ignore the equals sign
                    xmin = std::atof(optarg + 1);
                else if (option_name == "xmax")
                    // ignore the equals sign
                    xmax = std::atof(optarg + 1);
                else if(option_name == "xjump")
                    // ignore the equals sign
                    xjump = std::atof(optarg + 1);
                break;
        }
    }

    std::unique_ptr<std::ifstream> file_input_ptr;
    if(optind < argc){
        file_input_ptr = std::make_unique<std::ifstream>(argv[optind]);
    }

    // input stream for the problem data
    std::istream& problem_data = ((bool) file_input_ptr) ? *file_input_ptr : std::cin;

    // set up the equation of state 
    EoS eos;

    // parse the left and right states
    state uL, uR;
    problem_data >> uL.rho >> uL.u >> uL.p;
    problem_data >> uR.rho >> uR.u >> uR.p;

    // compute the star state
    auto Ustar = compute_star(uL, uR, eos);

    // compute the speed of sounds
    real_t aL = eos.csound(uL); 
    real_t aR = eos.csound(uR); 

    // parse the vector of wave speeds to sample
    std::vector<double> s_locs{};
    if(set_time)
        for(double value; problem_data >> value;) {
            real_t x_centered = value - xjump;
            s_locs.push_back(x_centered / set_time.value());
        }
    else
        for(double value; problem_data >> value;)
            s_locs.push_back(value);

    // sample the solution
    s_locs.shrink_to_fit();
    std::vector<state> out(s_locs.size());
    for(std::size_t i = 0; i < s_locs.size(); ++i)
        out[i] = sample(s_locs[i], uL, uR, aL, aR, Ustar, eos);

    // output the solution
    switch(ordering){
        case OUTPUT_ORDERING::BY_POINT:
            for(std::size_t i = 0; i < s_locs.size(); ++i){
                state u = out[i];
                std::cout << std::format("{:12.8e} {:12.8e} {:12.8e}\n", u.rho, u.u, u.p);
            }
            break;
        case OUTPUT_ORDERING::BY_VDIM:
            for(std::size_t i = 0; i < s_locs.size(); ++i){
                state u = out[i];
                std::cout << std::format("{:12.8e} ", u.rho);
            }
            std::cout << "\n";
            for(std::size_t i = 0; i < s_locs.size(); ++i){
                state u = out[i];
                std::cout << std::format("{:12.8e} ", u.u);
            }
            std::cout << "\n";
            for(std::size_t i = 0; i < s_locs.size(); ++i){
                state u = out[i];
                std::cout << std::format("{:12.8e} ", u.p);
            }
    }
    std::cout << std::flush;

    return 0;
}
