// The polynomial fit of the saturation vapour pressure used by saturation_vapour_pressure()
// (src/physics/air_properties.cpp): ln e_sat (Pa) of the Goff-Gratch equation on 10 C pieces
// from -60 to 80 C, a polynomial of degree 8 on each, the Chebyshev interpolant of the
// equation evaluated in long double, written as powers of u = 2 (T - T_low) / 10 - 1.
//
//   make vapour_pressure_fit && bin/vapour_pressure_fit
//
// prints the table of coefficients (as it stands in air_properties.cpp), says whether the
// table in the code is that table, and checks, every 0.0001 C from -60 to 80 C against the
// equation in long double, the largest relative error of saturation_vapour_pressure() and of
// the equation itself evaluated in double (goff_gratch_vapour_pressure()).
//
// It needs a long double wider than a double (x86-64 with gcc or clang: 64-bit mantissa).
// Where long double is a double (ARM Macs, MSVC) the coefficients come out slightly
// different and less accurate.

#include <cfloat>
#include <cmath>
#include <cstdio>

#include "../src/physics/air_properties.cpp"

namespace
{

typedef long double extended;

// the Goff-Gratch equation as goff_gratch_vapour_pressure() evaluates it, log10 e_sat (hPa),
// in long double
extended log10_vapour_pressure_hpa(extended temperature)
{
    const extended t = temperature + 273.16L;
    if (t <= 273.16L)
        return -9.09718L * (273.16L / t - 1) - 3.56654L * log10l(273.16L / t) + 0.876793L * (1 - t / 273.16L) +
               log10l(6.1071L);
    return -7.90298L * (373.16L / t - 1) + 5.02808L * log10l(373.16L / t) -
           1.3816e-07L * (powl(10, 11.344L * (1 - t / 373.16L)) - 1) +
           8.1328e-03L * (powl(10, -3.49149L * (373.16L / t - 1)) - 1) + log10l(1013.246L);
}

const double low_C = -60.0, piece_C = 10.0;
const int pieces = 14, degree = 8;

// the coefficients of one piece: the Chebyshev interpolant of ln e_sat at the degree + 1
// Chebyshev nodes of the piece, converted to powers of u
void fit_piece(int piece, double *coefficients)
{
    const int n = degree + 1;
    const extended low = low_C + piece * piece_C, high = low + piece_C;
    extended values[n], chebyshev[n];
    for (int k = 0; k < n; ++k)
    {
        const extended T = 0.5L * (high + low) + 0.5L * (high - low) * cosl(M_PIl * (k + 0.5L) / n);
        values[k] = 2.302585092994045684017991454684L * log10_vapour_pressure_hpa(T) + logl(100.0L);
    }
    for (int j = 0; j < n; ++j)
    {
        extended sum = 0;
        for (int k = 0; k < n; ++k)
            sum += values[k] * cosl(M_PIl * j * (k + 0.5L) / n);
        chebyshev[j] = 2.0L * sum / n;
    }
    chebyshev[0] *= 0.5L;
    // sum of c_j T_j(u) as powers of u, with T_0 = 1, T_1 = u, T_(j+1) = 2u T_j - T_(j-1)
    extended previous[n], current[n], next[n], powers[n];
    for (int i = 0; i < n; ++i)
        previous[i] = current[i] = powers[i] = 0;
    previous[0] = 1;
    current[1] = 1;
    for (int i = 0; i < n; ++i)
        powers[i] += chebyshev[0] * previous[i] + chebyshev[1] * current[i];
    for (int j = 2; j < n; ++j)
    {
        for (int i = 0; i < n; ++i)
            next[i] = (i ? 2 * current[i - 1] : 0) - previous[i];
        for (int i = 0; i < n; ++i)
        {
            powers[i] += chebyshev[j] * next[i];
            previous[i] = current[i];
            current[i] = next[i];
        }
    }
    for (int i = 0; i < n; ++i)
        coefficients[i] = (double)powers[i];
}

} // namespace

int main()
{
    if (LDBL_MANT_DIG <= DBL_MANT_DIG)
        std::fprintf(stderr, "warning: long double is no wider than double here; the fit is less accurate\n");

    bool same_as_code = ectophys::vapour_pressure_pieces == pieces && ectophys::vapour_pressure_degree == degree &&
                        ectophys::vapour_pressure_low_C == low_C && ectophys::vapour_pressure_piece_C == piece_C;
    std::printf("const double vapour_pressure_coefficients[vapour_pressure_pieces][vapour_pressure_degree + 1] = {\n");
    for (int p = 0; p < pieces; ++p)
    {
        double c[degree + 1];
        fit_piece(p, c);
        std::printf("    {");
        for (int i = 0; i <= degree; ++i)
        {
            std::printf("%s%.17g", i ? ", " : "", c[i]);
            if (same_as_code && c[i] != ectophys::vapour_pressure_coefficients[p][i])
                same_as_code = false;
        }
        std::printf("}, // %g to %g C\n", low_C + p * piece_C, low_C + (p + 1) * piece_C);
    }
    std::printf("};\n\n");
    std::printf("the table in src/physics/air_properties.cpp is %s\n",
                same_as_code ? "this table" : "NOT this table: replace it with the one above");

    double fit_error = 0.0, equation_error = 0.0;
    const int points = 1400000;
    for (int i = 0; i < points; ++i)
    {
        const double T = low_C + (pieces * piece_C) * (i + 0.37) / points;
        const extended exact = expl(2.302585092994045684017991454684L * log10_vapour_pressure_hpa(T)) * 100.0L;
        fit_error = std::fmax(fit_error, (double)fabsl((ectophys::saturation_vapour_pressure(T) - exact) / exact));
        equation_error =
            std::fmax(equation_error, (double)fabsl((ectophys::goff_gratch_vapour_pressure(T) - exact) / exact));
    }
    std::printf("largest relative error, -60 to 80 C, against the equation in long double:\n");
    std::printf("  saturation_vapour_pressure()   %.2e\n", fit_error);
    std::printf("  the equation in double         %.2e\n", equation_error);
    return 0;
}
