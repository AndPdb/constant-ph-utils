/*
 * This file is part of the GROMACS molecular simulation package.
 *
 * Copyright (c) 2021,2022, by the GROMACS development team, led by
 * Mark Abraham, David van der Spoel, Berk Hess, and Erik Lindahl,
 * and including many others, as listed in the AUTHORS file in the
 * top-level source directory and at http://www.gromacs.org.
 *
 * GROMACS is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public License
 * as published by the Free Software Foundation; either version 2.1
 * of the License, or (at your option) any later version.
 *
 * GROMACS is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with GROMACS; if not, see
 * http://www.gnu.org/licenses, or write to the Free Software Foundation,
 * Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA.
 *
 * If you want to redistribute modifications to GROMACS, please
 * consider that scientific software is very special. Version
 * control is crucial - bugs must be traceable. We will be happy to
 * consider code for inclusion in the official distribution, but
 * derived work must not be called official GROMACS. Details are found
 * in the README & COPYING files - if they are missing, get the
 * official version at http://www.gromacs.org.
 *
 * To help us fund GROMACS development, we humbly ask that you cite
 * the research papers on the package. Check out http://www.gromacs.org.
 */
/*
 * Audit harness of constant-ph-utils (tests/test_audit_potentials.py).
 *
 * The block between the two VERBATIM markers below is an unmodified copy of
 * lines 85-365 of src/gromacs/applied_forces/constant_ph/constant_ph.cpp of
 * GROMACS 2021-beta1 with the constant-pH code (2021-beta1 is the version
 * string of its cmake/gmxVersionInfo.cmake;
 * https://gitlab.com/gromacs-constantph/constantph,
 * commit 28807b1162cacd9dc797520bc509d12edca13d1a, folder gromacs-constantph;
 * constant_ph.cpp md5 0f65934c5237b01226cce29b2918aaa4): dwpPotential, dwpDvdl, pHPotential,
 * pHDvdl and init_lambda_dwp. Only the lines before the block (the
 * definitions these functions take from the headers of the same GROMACS
 * version: real, _real, gmx::square, BOLTZ) and main() after it were added.
 * GROMACS is licensed
 * under the LGPL 2.1 or later (notice above); this file keeps that licence.
 *
 * Build:  g++ -O2 -o constant_ph_potentials constant_ph_potentials.cpp
 * Run it in a scratch folder: init_lambda_dwp writes lambda_dwp.dat there.
 *   constant_ph_potentials params B1 B2 ...
 *       one line per barrier: barrier s f st m a b k d
 *   constant_ph_potentials energies B pKa pH T lambda1 lambda2 ...
 *       one line per lambda: lambda dwpPotential pHPotential, with the
 *       double-well parameters of init_lambda_dwp(B)
 * Values are printed with %.9g, which identifies a float exactly.
 */
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>

// src/gromacs/utility/real.h (single precision, the default GROMACS build)
typedef float real;
constexpr real operator"" _real(long double x) { return real(x); }
// src/gromacs/math/functions.h
namespace gmx
{
template<typename T>
T square(T x)
{
    return x * x;
}
} // namespace gmx
// src/gromacs/math/units.h
#define KILO (1e3)
#define BOLTZMANN (1.380649e-23)
#define AVOGADRO (6.02214076e23)
#define RGAS (BOLTZMANN * AVOGADRO)
#define BOLTZ (RGAS / KILO)
#ifndef M_1_SQRTPI
#    define M_1_SQRTPI 0.564189583547756286948
#endif

// ---- VERBATIM BEGIN: constant_ph.cpp lines 85-365 ----
real dwpPotential(const real xx,
                  const real s,
                  const real f,
                  const real st,
                  const real m,
                  const real a,
                  const real b,
                  const real k,
                  const real d)
{
    const real sInvSq = 1 / gmx::square(s);
    const real aInvSq = 1 / gmx::square(a);

    const real devRight    = xx - 1 - b;
    const real expRight    = std::exp(-0.5_real * gmx::square(devRight) * aInvSq);
    const real devLeft     = xx + b;
    const real expLeft     = std::exp(-0.5_real * gmx::square(devLeft) * aInvSq);
    const real devMid      = xx - 0.5_real;
    const real expMid      = std::exp(-0.5_real * gmx::square(devMid) * sInvSq);
    const real erfArgRight = st * (xx - 1 - m);
    const real erfArgLeft  = st * (xx + m);

    return -k * (expRight + expLeft) + d * expMid
           + f * 0.5_real * (2 + std::erf(erfArgRight) - std::erf(erfArgLeft));
}

real dwpDvdl(const real xx,
             const real s,
             const real f,
             const real st,
             const real m,
             const real a,
             const real b,
             const real k,
             const real d)
{
    const real sInvSq = 1 / gmx::square(s);
    const real aInvSq = 1 / gmx::square(a);

    const real devRight    = xx - 1 - b;
    const real expRight    = std::exp(-0.5_real * gmx::square(devRight) * aInvSq);
    const real devLeft     = xx + b;
    const real expLeft     = std::exp(-0.5_real * gmx::square(devLeft) * aInvSq);
    const real devMid      = xx - 0.5_real;
    const real expMid      = std::exp(-0.5_real * gmx::square(devMid) * sInvSq);
    const real erfArgRight = st * (xx - 1 - m);
    const real erfArgLeft  = st * (xx + m);

    return k * (devRight * expRight + devLeft * expLeft) * aInvSq - d * devMid * expMid * sInvSq
           + f * st * (std::exp(-gmx::square(erfArgRight)) - std::exp(-gmx::square(erfArgLeft))) * M_1_SQRTPI;
}

real pHPotential(const real xx, const real st, const real a, const real pH, const real pKa, const real referenceTemperature)
{
    const real expArg = (pKa > pH) ? -5 * st * (xx - 2 * a) : -5 * st * (xx - 1 + 2 * a);
    return (expArg > 5) ? BOLTZ * referenceTemperature * std::log(10.0_real) * (pKa - pH)
                                  * std::exp(-expArg) / (1 + std::exp(-expArg))
                        : BOLTZ * referenceTemperature * std::log(10.0_real) * (pKa - pH)
                                  / (1 + std::exp(expArg));
}

real pHDvdl(const real xx, const real st, const real a, const real pH, const real pKa, const real referenceTemperature)
{
    const real expArg = (pKa > pH) ? -5 * st * (xx - 2 * a) : -5 * st * (xx - 1 + 2 * a);
    return (expArg > 5) ? BOLTZ * referenceTemperature * std::log(10.0_real) * (pKa - pH) * (5 * st)
                                  * std::exp(-expArg) / gmx::square(1 + std::exp(-expArg))
                        : BOLTZ * referenceTemperature * std::log(10.0_real) * (pKa - pH) * (5 * st)
                                  * std::exp(expArg) / gmx::square(1 + std::exp(expArg));
    ;
}

std::array<real, 15> init_lambda_dwp(const real barrier)
{
    std::array<real, 15> lambda_dwp = { 0 };
    /* fields of array lambda_dwp are filled 08.08.2014 */
    FILE* fw1;
    real  s = 0.3;
    real  e1, e10, st, m;
    real  sig0, sig, x, x0;
    real  eps = 0.005;
    real  dg;
    real  v, vmin, vmin0, dv, iii;
    real  totx, totp, totxp;
    real  flagfor;
    int   ready;
    real  a, b, k, d;
    int   iter;
    int   max_iter;
    b        = -0.1;
    a        = 0.05;
    iter     = 0;
    max_iter = 10000;

    fw1   = fopen("lambda_dwp.dat", "w");
    iii   = barrier - 1.0;
    sig0  = 0.02;
    sig   = sig0;
    x0    = 0;
    vmin0 = 10.0;

    /* Note that the height of outer walls will be f+barrier/2 */

    // for f=50 follows
    //  real f=50.0;
    //  e1=1.45222;         /*e1=InverseErf[1-2.0/f]*/
    // e10=0.595116;        /*e10=InverseErf[1-20.0/f]*/

    // real f=100.0;
    // e1=1.64498;           /*e1=InverseErf[1-2.0/f]*/
    // e10=0.906194;         /*e10=InverseErf[1-20.0/f]*/

    // For f=1000 follows
    real f = 1000.0;
    e1     = 2.185;
    e10    = 1.645;

    lambda_dwp[0] = s;
    lambda_dwp[1] = f;
    lambda_dwp[2] = e1;
    lambda_dwp[3] = e10;

    st = (e1 - e10) / (2.0 * sig0);
    m  = 2.0 * sig0 * (2.0 * e1 - e10) / (e1 - e10);

    lambda_dwp[4] = st;
    lambda_dwp[5] = m;

    flagfor = iii;

    for (iii = flagfor; iii <= flagfor; iii = iii + 1)
    {
        dg   = 1.0 + iii;
        sig0 = 0.02;
        sig  = sig0;
        b    = -0.1;
        a    = 0.05;
        k    = dg / 2.0;
        d    = dg / 2.0;

        /* correct for the fact that the two minima are shallower than k=dg/2 due to the tails of
         * the central gaussian and the erf functions (basically bring the minima to the same value
         * of the two side gaussians before the central gaussian was added) */

        vmin = vmin0;
        for (x = -0.1; x <= 0.2; x = x + 0.001)
        {
            v = dwpPotential(x, s, f, st, m, a, b, k, d);
            if (v < vmin)
            {
                vmin = v;
            }
        }
        k = k + dg / 2.0 + vmin;

        /* adjust location minima and width boltzmann distribution therein to the target values (0,1 and sig0) */

        ready = 0;
        while (ready == 0) /*while which correspond to repeat begin*/

        {
            vmin = vmin0;
            for (x = -0.1; x < 0.2; x = x + 0.001)
            {
                v = dwpPotential(x, s, f, st, m, a, b, k, d);
                if (v < vmin)
                {
                    vmin = v;
                }
            }
            k = k + dg / 2.0 + vmin;

            x    = 0.5;
            totp = 0;
            totx = 0;
            while (x > -0.2)
            {
                v = dwpPotential(x, s, f, st, m, a, b, k, d);
                if (v <= 0)
                {
                    totp = totp + std::exp(-v);
                    totx = totx + x * std::exp(-v);
                }
                x = x - 0.001;
            }
            x0 = totx / totp;

            x     = 0.5;
            totxp = 0;
            while (x > -0.2)
            {
                v = dwpPotential(x, s, f, st, m, a, b, k, d);
                if (v <= 0)
                {
                    totxp = totxp + ((x - x0) * (x - x0) * std::exp(-v));
                }
                x = x - 0.001;
            }
            sig = std::sqrt(totxp / totp);
            b   = b + 0.01 * x0;
            a   = a / (1.0 + 0.01 * (sig - sig0) / sig0);

            for (x = -0.2; x <= 1.2; x = x + 0.001)
            {
                v = dwpPotential(x, s, f, st, m, a, b, k, d);
            }

            if ((std::abs(x0) <= eps) && (std::abs(sig - sig0) / sig0 <= eps))
            {
                ready = 1;
                for (x = -1.0; x <= 2.0; x = x + 0.001)
                {
                    v  = dwpPotential(x, s, f, st, m, a, b, k, d);
                    dv = dwpPotential(x, s, f, st, m, a, b, k, d);
                    fprintf(fw1, "%f %f\n", x, v);
                }
                lambda_dwp[6] = a;
                lambda_dwp[7] = b;
                lambda_dwp[8] = k;
                lambda_dwp[9] = d;
            }

            if (iii < -0.55)
            {
                k     = 0;
                d     = 0;
                ready = 1;
                for (x = -1.0; x <= 2.0; x = x + 0.001)
                {
                    v  = dwpPotential(x, s, f, st, m, a, b, k, d);
                    dv = dwpDvdl(x, s, f, st, m, a, b, k, d);
                    fprintf(fw1, "%f %f\n", x, v);
                }
                lambda_dwp[6] = a;
                lambda_dwp[7] = b;
                lambda_dwp[8] = k;
                lambda_dwp[9] = d;
                if (barrier != 0.)
                {
                    fprintf(stderr, "Warning: Barrier changed from %f to zero\n", barrier);
                }
                fprintf(stderr, "Parameters double well potential:\n");
                fprintf(stderr, "a = %f b = %f k = %f d = %f dg = %f \n", a, b, k, d, dg);
                fprintf(stderr, "m = %f st = %f \n", m, st);
                fprintf(stderr, "\n");
            }

            iter++;

            if (iter > max_iter)
            {
                ready = 1;
                for (x = -1.0; x <= 2.0; x = x + 0.001)
                {
                    v  = dwpPotential(x, s, f, st, m, a, b, k, d);
                    dv = dwpDvdl(x, s, f, st, m, a, b, k, d);
                    fprintf(fw1, "%f %f %f\n", x, v, dv);
                }
                lambda_dwp[6] = a;
                lambda_dwp[7] = b;
                lambda_dwp[8] = k;
                lambda_dwp[9] = d;
                fprintf(stderr,
                        "Warning: double well potential did not converge to tolerance limit eps=%f "
                        "in max iter=%d\n",
                        eps, max_iter);
                fprintf(stderr,
                        "Warning: check the shape of the double well potential in "
                        "lambda_dwp.dat\n");
                fprintf(stderr, "Parameters double well potential:\n");
                fprintf(stderr, "a = %f b = %f k = %f d = %f dg = %f \n", a, b, k, d, dg);
                fprintf(stderr, "m = %f st = %f \n", m, st);
                fprintf(stderr, "\n");
            }

        } /* endwhile of repeat begin */

    } /* end for */

    fclose(fw1);
    return lambda_dwp;
}
// ---- VERBATIM END ----

int main(int argc, char** argv)
{
    if (argc >= 2 && std::strcmp(argv[1], "params") == 0)
    {
        for (int i = 2; i < argc; i++)
        {
            const real barrier = std::atof(argv[i]);
            const auto p       = init_lambda_dwp(barrier);
            std::printf("%.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g %.9g\n", barrier, p[0], p[1],
                        p[4], p[5], p[6], p[7], p[8], p[9]);
        }
        return 0;
    }
    if (argc >= 6 && std::strcmp(argv[1], "energies") == 0)
    {
        const real barrier     = std::atof(argv[2]);
        const real pKa         = std::atof(argv[3]);
        const real pH          = std::atof(argv[4]);
        const real temperature = std::atof(argv[5]);
        const auto p           = init_lambda_dwp(barrier);
        for (int i = 6; i < argc; i++)
        {
            const real x = std::atof(argv[i]);
            std::printf("%.9g %.9g %.9g\n", x,
                        dwpPotential(x, p[0], p[1], p[4], p[5], p[6], p[7], p[8], p[9]),
                        pHPotential(x, p[4], p[6], pH, pKa, temperature));
        }
        return 0;
    }
    std::fprintf(stderr,
                 "usage: %s params B1 B2 ... | energies B pKa pH T lambda1 lambda2 ...\n",
                 argv[0]);
    return 2;
}
