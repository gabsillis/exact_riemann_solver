#include <tuple>
#include "riemann_euler_1d.hpp"

namespace riemann::euler {

    [[nodiscard]]
    auto guess_p_star(state uL, state uR, EoS eos) noexcept 
    -> real_t 
    {
        real_t quser = 2.0;

        // get the sound speeds
        real_t aL = eos.csound(uL);
        real_t aR = eos.csound(uR);

        real_t cup = 0.25 * (uL.rho + uR.rho) * (aL + aR);
        real_t ppv = 0.5 * (uL.p + uR.p) + 0.5 * (uL.u - uR.u) * cup;
        ppv = std::max(0.0, ppv);
        real_t pmin = std::min(uL.p, uR.p);
        real_t pmax = std::max(uL.p, uR.p);
        real_t qmax = pmax / pmin;

        if(qmax <= quser and pmin <= ppv and ppv <= pmax) {
            // primitive variable linearized solution
            return ppv;
        } else if(ppv <= pmin) {
            // two rarefaction 
            real_t pq = std::pow(uL.p / uR.p, eos.G1);
            real_t uM = (pq * uL.u / aL + uR.u / aR + eos.G4 * (pq - 1)) /
                (pq / aL + 1.0 / aR);
            real_t ptL = 1.0 + eos.G7 * (uL.u - uM) / aL;
            real_t ptR = 1.0 + eos.G7 * (uM - uR.u) / aR;
            return 0.5 * (uL.p * std::pow(ptL, eos.G3) + uR.p * std::pow(ptR, eos.G3));
        } else {
            // two shock estimate 
            real_t geL = std::sqrt((eos.G5 / uL.rho) / (eos.G6 * uL.p + ppv));
            real_t geR = std::sqrt((eos.G5 / uR.rho) / (eos.G6 * uR.p + ppv));
            return (geL * uL.p + geR * uR.p - (uR.u - uL.u)) / (geL + geR);
        }
    }

    [[nodiscard]]
    auto compute_star(state uL, state uR, EoS eos, real_t tol, int kmax ) noexcept
    -> star_state
    {
        real_t p_star = guess_p_star(uL, uR, eos);

        // constants for left pressure residual
        real_t aL = eos.csound(uL);
        real_t A_L = eos.G5 / uL.rho;
        real_t B_L = eos.G6 * uL.p;

        // constants for right pressure residual
        real_t A_R = eos.G5 / uR.rho;
        real_t B_R = eos.G6 * uR.p;
        real_t aR = eos.csound(uR);

        // lambdas for pressure residuals
        // and respective derivatives
        // Eqns (4.6) and (4.7) and (4.37)
        auto compute_fL = [eos, uL, aL, A_L, B_L](real_t p) -> std::tuple<real_t, real_t>
        {
            if(p <= uL.p) {
                // rarefaction wave
                real_t term1 = eos.G4 * aL;
                real_t p_ratio = p / uL.p;
                real_t term2 = std::pow(p_ratio, eos.G1) - 1.0;
                real_t f = term1 * term2;
                real_t df = 1.0 / (uL.rho * aL) * std::pow(p_ratio, -eos.G2);
                return std::tuple{f, df};
            } else {
                // shock wave
                real_t Q = std::sqrt(A_L / (p + B_L));
                real_t f = (p - uL.p) * Q;
                real_t df = (1 - 0.5 * (p - uL.p) / (B_L + p)) * Q;
                return std::tuple{f, df};
            }
        };
        auto compute_fR = [eos, uR, aR, A_R, B_R](real_t p) -> std::tuple<real_t, real_t>
        {
            if(p <= uR.p) {
                // rarefaction wave
                real_t term1 = eos.G4 * aR;
                real_t p_ratio = p / uR.p;
                real_t term2 = std::pow(p_ratio, eos.G1) - 1.0;
                real_t f = term1 * term2;
                real_t df = 1.0 / (uR.rho * aR) * std::pow(p_ratio, -eos.G2);
                return std::tuple{f, df};
            } else {
                // shock wave
                real_t Q = std::sqrt(A_R / (p + B_R));
                real_t f = (p - uR.p) * Q;
                real_t df = (1 - 0.5 * (p - uR.p) / (B_R + p)) * Q;
                return std::tuple{f, df};
            }
        };

        // difference of velocities
        real_t del_u = uR.u - uL.u;

        // Newton-Raphson loop
        for(int k = 0; k < kmax; ++k){

            auto [fL, dfL] = compute_fL(p_star);
            auto [fR, dfR] = compute_fR(p_star);
            // residual Equation (4.36)
            real_t res = (fL + fR + del_u);
            real_t dres = dfL + dfR;

            // Newton-Raphson update
            real_t dp = -res / dres;

            real_t change = 2 * std::abs(dp / (2 * p_star + dp));
            p_star += dp;

            // convergence test
            if(change < tol)
                break;

            // safegaurd
            if (p_star < 0)
                p_star = tol;
        }

        // compute the star state velocity
        auto [fL, dfL] = compute_fL(p_star);
        auto [fR, dfR] = compute_fR(p_star);
        real_t u_star = 0.5 * (uL.u + uR.u + fR - fL);

        return star_state{.p = p_star, .u = u_star};
    }


    [[nodiscard]]
    auto sample( real_t s, state uL, state uR, real_t aL, real_t aR, star_state Ustar, EoS eos ) noexcept
    -> state
    {
        auto [pM, uM] = Ustar;

        if(s < uM){
            // left of contact
            if(pM < uL.p){
                // we have a rarefaction wave 

                real_t shL = uL.u - aL;

                if(s <= shL){
                    // to the left of the rarefaction 
                    return uL;
                } else {
                    real_t aML = aL * std::pow(pM / uL.p, eos.G1);
                    real_t stL = uM - aML;

                    if(s >= stL){
                        // in the left star state 
                        real_t rho = uL.rho * std::pow(pM / uL.p, 1.0 / eos.gamma);
                        return state{ rho, uM, pM };
                    } else {
                        // in the left fan
                        real_t u = eos.G5 * (aL + eos.G7 * uL.u + s);
                        real_t a = eos.G5 * (aL + eos.G7 * (uL.u - s));
                        real_t rho = uL.rho * std::pow(a / aL, eos.G4);
                        real_t p = uL.p * std::pow(a / aL, eos.G3);
                        return state{rho, u, p};                    }
                }
            } else {
                // we have a shock
                real_t pML = pM / uL.p;
                real_t sL = uL.u - aL * std::sqrt(eos.G2 * pML + eos.G1);

                if(s <= sL){
                    // in left data state
                    return uL;
                } else {
                    // in left star state 
                    real_t rho = uL.rho * (pML + eos.G6) / (pML * eos.G6 + 1.0);
                    return state{rho, uM, pM};
                }
            }
        } else {
            // right of contact
            if(pM > uR.p){
                // right shock
                real_t pMR = pM / uR.p;
                real_t sR = uR.u + aR * std::sqrt(eos.G2 * pMR + eos.G1);

                if( s >= sR){
                    // in right data state 
                    return uR;
                } else {
                    // in right star state
                    real_t rho = uR.rho * (pMR + eos.G6) / (pMR * eos.G6 + 1);
                    return state{rho, uM, pM};
                }
            } else {
                // right rarefaction
                real_t shR = uR.u + aR;

                if(s >= shR) {
                    // right data state 
                    return uR;
                } else {
                    real_t aMR = aR * std::pow(pM / uR.p, eos.G1);
                    real_t stR = uM + aMR;

                    if(s <= stR){
                        // inside right star state
                        real_t rho = uR.rho * std::pow(pM / uR.p, 1.0 / eos.gamma);
                        return state{rho, uM, pM};
                    } else {
                        // inside right fan
                        real_t u = eos.G5 * (-aR + eos.G7 * uR.u + s);
                        real_t a = eos.G5 * (aR - eos.G7 * (uR.u - s));
                        real_t rho = uR.rho * std::pow(a / aR, eos.G4);
                        real_t p = uR.p * std::pow(a / aR, eos.G3);
                        return state{rho, u, p};
                    }
                }
            }
        }
    }
}
