/**
 * @brief Riemann Solver program based on Toro
 * Eleuterio F. Toro 
 * Riemann Solvers and Numerical Methods for Fluid Dynamics
 * A Practical Introduction 
 * Third Edition
 * 2009
 * Springer-Verlag Berlin Heidelberg
 * doi: 10.1007/978-3-540-49834-6
 * ISBN 978-3-540-25202-3
 */

#pragma once
#include <cmath>

namespace riemann::euler {

    using real_t = double;

    struct state {
        /// density
        real_t rho;
        /// velocity
        real_t u;
        /// pressure
        real_t p;
    };

    struct star_state {
        /// pressure in the star state 
        real_t p;

        /// velocity in the star state
        real_t u;
    };

    struct EoS {
        /// Gas constant and ratio of specific heats for Ideal gases
        const real_t gamma;

        // gamma related constants (γ - 1) / (2 γ)
        const real_t G1;

        // gamma related constants (γ + 1) / (2 γ)
        const real_t G2;

        // gamma related constants 2 γ / (γ - 1)
        const real_t G3;

        // gamma related constants 2 / (γ - 1)
        const real_t G4;

        // gamma related constants 2 / (γ + 1)
        const real_t G5;

        // gamma related constants (γ - 1) / (γ + 1)
        const real_t G6;

        // gamma related constants (γ - 1) / 2
        const real_t G7;

        // gamma related constants (γ - 1)
        const real_t G8;

        explicit constexpr 
        EoS(real_t gamma_ = 1.4) noexcept
        : gamma{gamma_}, G1{(gamma_ - 1) / (2 * gamma_)},
            G2{(gamma_ + 1) / (2 * gamma_)},
            G3{2.0 * gamma_ / (gamma_ - 1.0)},
            G4{2.0 / (gamma_ - 1.0)},
            G5{2.0 / (gamma_ + 1.0)},
            G6{(gamma_ - 1.0) / (gamma_ + 1.0)},
            G7{(gamma_ - 1.0) / 2.0},
            G8{gamma_ - 1.0}
        {}

        /**
         * @brief compute the speed of sound given the state 
         * @param u_state the density, velocity, and pressure to compute the speed of sound for 
         * @return the speed of sound 
         */
        [[nodiscard]] constexpr 
        auto csound(state u_state) const noexcept
        -> real_t 
        {
            auto [rho, u, p] = u_state;
            return std::sqrt( gamma * p / rho );
        }
    };

    /*
     * @brief compute the star state 
     * @param uL the left state of the Riemann problem 
     * @param uR the right state of the Riemann problem 
     * @param eos the equation of state
     * @param tol the convergence tolerance 
     * @param kmax the maximum number of Newton-Raphson iterations to take
     * @return the star state pressure and velocity
     */
    [[nodiscard]]
    auto compute_star(state uL, state uR, EoS eos, real_t tol = 1e-6, int kmax = 20 ) noexcept
    -> star_state;

    /*
     * @brief sample the solution to the Riemann problem
     * @param s the wave speed of the sampling positon (x / t)
     * @param uL the left state of the Riemann problem 
     * @param uR the right state of the Riemann problem 
     * @param aL the speed of sound for the left state 
     * @param aR the speed of sound for the right state
     * @param Ustar the precomputed star state solution
     * @param eos the equation of state
     * @return the Riemann problem sampled at the location
     */
    [[nodiscard]]
    auto sample( real_t s, state uL, state uR, real_t aL, real_t aR, star_state Ustar, EoS eos ) noexcept
    -> state;
}
