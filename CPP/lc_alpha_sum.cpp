#include "EvtGenModels/EvtThreeBodyDecays.hh"
#include "ThreeBodyAmplitudeModel.hh"
#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <iomanip>
#include <string>
#include <random>
#include "TH2D.h"

using json = nlohmann::json;

// Pauli-Matrizen
const std::complex<double> pauli[3][2][2] = {
    {{0, 1}, {1, 0}},
    {{0, std::complex<double>(0, -1)},
     {std::complex<double>(0, 1), 0}},
    {{1, 0}, {0, -1}}};

// Werte für Spin-1/2
const double helicities[2] = {-0.5, +0.5};

int helicity_to_index(double h)
{
    if (h == -0.5)
        return 1;
    if (h == +0.5)
        return 0;
    return -1;
}

inline double lambda(double x, double y, double z)
{
    return x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z;
}

// Check if point is within physical phase space using Kibble function
// Based on PDG Three-body phase space: Kibble function must be negative for physical region
inline bool is_within_phasespace(double s12, double s23, double m0, double m1, double m2, double m3)
{
    double m0_sq = m0 * m0;
    double m1_sq = m1 * m1;
    double m2_sq = m2 * m2;
    double m3_sq = m3 * m3;

    double s13 = m0_sq + m1_sq + m2_sq + m3_sq - s12 - s23;

    // Compute the three lambda functions
    double lambda_s12 = lambda(m0_sq, s12, m3_sq);
    double lambda_s23 = lambda(m0_sq, s23, m1_sq);
    double lambda_s13 = lambda(m0_sq, s13, m2_sq);

    // Kibble function: must be negative for physical region
    double kibble = lambda(lambda_s12, lambda_s23, lambda_s13);

    return kibble <= 0.0;
}

inline MandelstamTuple invariants(
    double m1, double m2, double m3, double m0,
    double s12 = -1.0, double s23 = -1.0, double s13 = -1.0)
{
    double sumsq = m1 * m1 + m2 * m2 + m3 * m3 + m0 * m0;
    int n_missing = (s12 < 0) + (s23 < 0) + (s13 < 0);
    if (n_missing != 1)
    {
        throw std::invalid_argument("Exactly two invariants must be given");
    }
    if (s13 < 0)
    {
        return MandelstamTuple{s12, s23, sumsq - s12 - s23};
    }
    else if (s12 < 0)
    {
        return MandelstamTuple{sumsq - s23 - s13, s23, s13};
    }
    else
    {
        return MandelstamTuple{s12, sumsq - s13 - s12, s13};
    }
}

std::array<double, 3> compute_polarimetry(
    MandelstamTuple mandelstam,
    ThreeBodyAmplitudeModel *model,
    int reference_subsystem = 1)
{
    std::complex<double> numerator[3] = {0, 0, 0};
    double denominator = 0.0;

    for (int l0 = 0; l0 < 2; ++l0)
    {
        for (int l0p = 0; l0p < 2; ++l0p)
        {
            for (int l1 = 0; l1 < 2; ++l1)
            {
                std::vector<int> hels_A = {helicity_to_index(helicities[l1]), 0, 0, helicity_to_index(helicities[l0])};
                std::vector<int> hels_Ap = {helicity_to_index(helicities[l1]), 0, 0, helicity_to_index(helicities[l0p])};
                auto A = model->amplitude(mandelstam, hels_A, reference_subsystem);
                auto Ap = model->amplitude(mandelstam, hels_Ap, reference_subsystem);

                for (int i = 0; i < 3; ++i)
                {
                    numerator[i] += std::conj(A) * pauli[i][l0][l0p] * Ap;
                }
                denominator += std::norm(A);
            }
        }
    }

    denominator = model->intensity(mandelstam, reference_subsystem);
    std::array<double, 3> alpha;
    for (int i = 0; i < 3; ++i)
    {
        alpha[i] = numerator[i].real() / denominator;
    }
    return alpha;
}

struct AlphaAverages
{
    double weighted_alpha_x;
    double weighted_alpha_y;
    double weighted_alpha_z;
    double weighted_alpha_norm;
    double magnitude_of_mean;
    int n_valid_points;
    double sum_intensity;
    // Sampling uncertainties (standard error)
    double uncertainty_alpha_x;
    double uncertainty_alpha_y;
    double uncertainty_alpha_z;
    double uncertainty_alpha_norm;
    // Polar coordinates
    double theta; // θ = arccos(alpha_z / |alpha|)
    double phi;   // φ = π - atan2(alpha_y, -alpha_x)
    double uncertainty_theta;
    double uncertainty_phi;
};

// Monte Carlo phase space sampling (matching Python's generate_phasespace_sample)
// Uses rejection sampling to generate events uniformly distributed in phase space
AlphaAverages compute_alpha_averages_mc(
    ThreeBodyAmplitudeModel *model,
    double mParent, double mDaug1, double mDaug2, double mDaug3,
    int n_events, int reference_frame, unsigned int seed = 0)
{
    std::cout << "\n========================================" << std::endl;
    std::cout << "Method 1: Monte Carlo Phase Space Sampling" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Generating " << n_events << " phase space events using rejection sampling..." << std::endl;

    // Phase space limits
    double s23_min = pow(mDaug2 + mDaug3, 2);
    double s23_max = pow(mParent - mDaug1, 2);
    double s13_min = pow(mDaug1 + mDaug3, 2);
    double s13_max = pow(mParent - mDaug2, 2);

    // Random number generator
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> dist_s23(s23_min, s23_max);
    std::uniform_real_distribution<double> dist_s13(s13_min, s13_max);

    double sum_alpha_x_times_intensity = 0.0;
    double sum_alpha_y_times_intensity = 0.0;
    double sum_alpha_z_times_intensity = 0.0;
    double sum_alpha_norm_times_intensity = 0.0; // Σ(|α| · I) für Unsicherheit
    double sum_alpha_norm_sq_times_intensity = 0.0;
    double sum_intensity = 0.0;
    // For computing uncertainties (variance of weighted mean)
    double sum_alpha_x_sq_times_intensity = 0.0;
    double sum_alpha_y_sq_times_intensity = 0.0;
    double sum_alpha_z_sq_times_intensity = 0.0;
    int n_valid_points = 0;
    int n_attempts = 0;
    int max_attempts = n_events * 1000; // Safety limit to prevent infinite loop

    // Use rejection sampling to generate exactly n_events valid phase space points
    while (n_valid_points < n_events && n_attempts < max_attempts)
    {
        n_attempts++;

        double s23 = dist_s23(rng);
        double s13 = dist_s13(rng);

        // Compute third invariant
        double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

        // Check if point is within physical phase space using Kibble function
        if (!is_within_phasespace(s12, s23, mParent, mDaug1, mDaug2, mDaug3))
        {
            continue;
        }

        MandelstamTuple sigma_calc = {s23, s13, s12};

        // Compute intensity and polarimetry
        double intensity = model->intensity(sigma_calc, reference_frame);

        // Skip NaN or non-positive intensities
        if (std::isnan(intensity) || intensity <= 0.0)
        {
            continue;
        }

        auto alpha = compute_polarimetry(sigma_calc, model, reference_frame);

        // Skip if any alpha component is NaN
        if (std::isnan(alpha[0]) || std::isnan(alpha[1]) || std::isnan(alpha[2]))
        {
            continue;
        }

        // Accumulate weighted sums
        sum_alpha_x_times_intensity += alpha[0] * intensity;
        sum_alpha_y_times_intensity += alpha[1] * intensity;
        sum_alpha_z_times_intensity += alpha[2] * intensity;

        double alpha_norm_sq = alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2];
        double alpha_norm = std::sqrt(alpha_norm_sq);
        sum_alpha_norm_times_intensity += alpha_norm * intensity;
        sum_alpha_norm_sq_times_intensity += alpha_norm_sq * intensity;

        // For uncertainty calculation
        sum_alpha_x_sq_times_intensity += alpha[0] * alpha[0] * intensity;
        sum_alpha_y_sq_times_intensity += alpha[1] * alpha[1] * intensity;
        sum_alpha_z_sq_times_intensity += alpha[2] * alpha[2] * intensity;

        sum_intensity += intensity;
        n_valid_points++;
    }

    if (n_valid_points < n_events)
    {
        std::cerr << "Warning: Could only generate " << n_valid_points << " valid events out of "
                  << n_events << " requested (after " << n_attempts << " attempts)" << std::endl;
    }

    AlphaAverages result;
    if (sum_intensity > 0.0)
    {
        result.weighted_alpha_x = sum_alpha_x_times_intensity / sum_intensity;
        result.weighted_alpha_y = sum_alpha_y_times_intensity / sum_intensity;
        result.weighted_alpha_z = sum_alpha_z_times_intensity / sum_intensity;
        result.weighted_alpha_norm = std::sqrt(sum_alpha_norm_sq_times_intensity / sum_intensity);
        result.magnitude_of_mean = std::sqrt(
            result.weighted_alpha_x * result.weighted_alpha_x +
            result.weighted_alpha_y * result.weighted_alpha_y +
            result.weighted_alpha_z * result.weighted_alpha_z);
        result.n_valid_points = n_valid_points;
        result.sum_intensity = sum_intensity;

        // Compute sampling uncertainties (standard error of weighted mean)
        // Var(weighted mean) = sum(w_i^2 * (x_i - mean)^2) / (sum(w_i))^2
        // For uniform weights: SE = sqrt(Var(x) / n)
        // For intensity weights: SE = sqrt(sum(w * x^2) / sum(w) - mean^2) / sqrt(n_eff)
        // where n_eff = (sum(w))^2 / sum(w^2)
        // Simplified: uncertainty = sqrt((<x^2> - <x>^2) / n) for effective sample size

        double var_alpha_x = (sum_alpha_x_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_x * result.weighted_alpha_x);
        double var_alpha_y = (sum_alpha_y_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_y * result.weighted_alpha_y);
        double var_alpha_z = (sum_alpha_z_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_z * result.weighted_alpha_z);
        // For |α|: Var(|α|) = <|α|²> - <|α|>²
        double mean_alpha_norm = sum_alpha_norm_times_intensity / sum_intensity;
        double var_alpha_norm = (sum_alpha_norm_sq_times_intensity / sum_intensity) -
                                (mean_alpha_norm * mean_alpha_norm);

        // Standard error: SE = sqrt(Var / n)
        result.uncertainty_alpha_x = std::sqrt(std::max(0.0, var_alpha_x) / n_valid_points);
        result.uncertainty_alpha_y = std::sqrt(std::max(0.0, var_alpha_y) / n_valid_points);
        result.uncertainty_alpha_z = std::sqrt(std::max(0.0, var_alpha_z) / n_valid_points);
        result.uncertainty_alpha_norm = std::sqrt(std::max(0.0, var_alpha_norm) / n_valid_points);

        // Compute polar coordinates
        // θ = arccos(alpha_z / |alpha|)
        // φ = π - atan2(alpha_y, -alpha_x)
        result.theta = std::acos(result.weighted_alpha_z / result.magnitude_of_mean);
        result.phi = M_PI - std::atan2(result.weighted_alpha_y, -result.weighted_alpha_x);

        // Compute uncertainties for polar coordinates using error propagation
        // For θ = arccos(α_z / |α|):
        // ∂θ/∂α_x = (α_x * α_z) / (|α|² * √(1 - (α_z/|α|)²))
        // ∂θ/∂α_y = (α_y * α_z) / (|α|² * √(1 - (α_z/|α|)²))
        // ∂θ/∂α_z = -√(1 - (α_z/|α|)²) / |α|
        double ax = result.weighted_alpha_x;
        double ay = result.weighted_alpha_y;
        double az = result.weighted_alpha_z;
        double mag = result.magnitude_of_mean;
        double mag_sq = mag * mag;
        double cos_theta = az / mag;
        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        double dtheta_dax = (ax * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_day = (ay * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_daz = -sin_theta / mag;

        result.uncertainty_theta = std::sqrt(
            dtheta_dax * dtheta_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dtheta_day * dtheta_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y +
            dtheta_daz * dtheta_daz * result.uncertainty_alpha_z * result.uncertainty_alpha_z);

        // For φ = π - atan2(α_y, -α_x):
        // ∂φ/∂α_x = α_y / (α_x² + α_y²)
        // ∂φ/∂α_y = α_x / (α_x² + α_y²)
        double rho_sq = ax * ax + ay * ay;
        double dphi_dax = ay / std::max(rho_sq, 1e-20);
        double dphi_day = ax / std::max(rho_sq, 1e-20);

        result.uncertainty_phi = std::sqrt(
            dphi_dax * dphi_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dphi_day * dphi_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y);
    }
    else
    {
        std::cerr << "Warning: No valid phase-space points found in MC sampling!" << std::endl;
        result = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    }

    std::cout << "Generated " << n_valid_points << " valid events from " << n_attempts
              << " attempts (" << (100.0 * n_valid_points / n_attempts) << "% acceptance)" << std::endl;

    return result;
}

// Load a polarimetry-field JSON exported from the notebook (export_polarimetry_field)
// and compute polarimetry/intensity on the exact same grid nodes.
AlphaAverages compute_alpha_averages_from_export(
    const std::string &filename,
    ThreeBodyAmplitudeModel *model,
    double mParent, double mDaug1, double mDaug2, double mDaug3,
    int reference_frame)
{
    std::ifstream f(filename);
    if (!f)
        throw std::runtime_error("Could not open export file: " + filename);

    nlohmann::json j;
    f >> j;

    if (!j.contains("m^2_Kpi") || !j.contains("m^2_pK"))
        throw std::runtime_error("Export JSON missing required keys 'm^2_Kpi' and 'm^2_pK'");

    std::vector<double> sigma1 = j["m^2_Kpi"].get<std::vector<double>>();
    std::vector<double> sigma2 = j["m^2_pK"].get<std::vector<double>>();

    double sumsq = mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 + mParent * mParent;

    double sum_alpha_x_times_intensity = 0.0;
    double sum_alpha_y_times_intensity = 0.0;
    double sum_alpha_z_times_intensity = 0.0;
    double sum_alpha_norm_times_intensity = 0.0;
    double sum_alpha_norm_sq_times_intensity = 0.0;
    double sum_intensity = 0.0;
    // For computing uncertainties
    double sum_alpha_x_sq_times_intensity = 0.0;
    double sum_alpha_y_sq_times_intensity = 0.0;
    double sum_alpha_z_sq_times_intensity = 0.0;
    int n_valid_points = 0;

    for (size_t i = 0; i < sigma1.size(); ++i)
    {
        double s13 = sigma1[i];
        for (size_t jidx = 0; jidx < sigma2.size(); ++jidx)
        {
            double s23 = sigma2[jidx];
            double s12 = sumsq - s13 - s23;

            if (!is_within_phasespace(s12, s23, mParent, mDaug1, mDaug2, mDaug3))
                continue;

            MandelstamTuple sigma_calc = {s23, s13, s12};

            double intensity = model->intensity(sigma_calc, reference_frame);
            if (std::isnan(intensity) || intensity <= 0.0)
                continue;

            auto alpha = compute_polarimetry(sigma_calc, model, reference_frame);
            if (std::isnan(alpha[0]) || std::isnan(alpha[1]) || std::isnan(alpha[2]))
                continue;

            sum_alpha_x_times_intensity += alpha[0] * intensity;
            sum_alpha_y_times_intensity += alpha[1] * intensity;
            sum_alpha_z_times_intensity += alpha[2] * intensity;

            double alpha_norm_sq = alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2];
            double alpha_norm = std::sqrt(alpha_norm_sq);
            sum_alpha_norm_times_intensity += alpha_norm * intensity;
            sum_alpha_norm_sq_times_intensity += alpha_norm_sq * intensity;

            // For uncertainty calculation
            sum_alpha_x_sq_times_intensity += alpha[0] * alpha[0] * intensity;
            sum_alpha_y_sq_times_intensity += alpha[1] * alpha[1] * intensity;
            sum_alpha_z_sq_times_intensity += alpha[2] * alpha[2] * intensity;

            sum_intensity += intensity;
            n_valid_points++;
        }
    }

    AlphaAverages result;
    if (sum_intensity > 0.0)
    {
        result.weighted_alpha_x = sum_alpha_x_times_intensity / sum_intensity;
        result.weighted_alpha_y = sum_alpha_y_times_intensity / sum_intensity;
        result.weighted_alpha_z = sum_alpha_z_times_intensity / sum_intensity;
        result.weighted_alpha_norm = std::sqrt(sum_alpha_norm_sq_times_intensity / sum_intensity);
        result.magnitude_of_mean = std::sqrt(
            result.weighted_alpha_x * result.weighted_alpha_x +
            result.weighted_alpha_y * result.weighted_alpha_y +
            result.weighted_alpha_z * result.weighted_alpha_z);
        result.n_valid_points = n_valid_points;
        result.sum_intensity = sum_intensity;

        // Compute sampling uncertainties
        double mean_alpha_norm = sum_alpha_norm_times_intensity / sum_intensity;
        double var_alpha_x = (sum_alpha_x_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_x * result.weighted_alpha_x);
        double var_alpha_y = (sum_alpha_y_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_y * result.weighted_alpha_y);
        double var_alpha_z = (sum_alpha_z_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_z * result.weighted_alpha_z);
        double var_alpha_norm = (sum_alpha_norm_sq_times_intensity / sum_intensity) -
                                (mean_alpha_norm * mean_alpha_norm);

        result.uncertainty_alpha_x = std::sqrt(std::max(0.0, var_alpha_x) / n_valid_points);
        result.uncertainty_alpha_y = std::sqrt(std::max(0.0, var_alpha_y) / n_valid_points);
        result.uncertainty_alpha_z = std::sqrt(std::max(0.0, var_alpha_z) / n_valid_points);
        result.uncertainty_alpha_norm = std::sqrt(std::max(0.0, var_alpha_norm) / n_valid_points);

        // Compute polar coordinates
        result.theta = std::acos(result.weighted_alpha_z / result.magnitude_of_mean);
        result.phi = M_PI - std::atan2(result.weighted_alpha_y, -result.weighted_alpha_x);

        // Compute uncertainties for polar coordinates using error propagation
        double ax = result.weighted_alpha_x;
        double ay = result.weighted_alpha_y;
        double az = result.weighted_alpha_z;
        double mag = result.magnitude_of_mean;
        double mag_sq = mag * mag;
        double cos_theta = az / mag;
        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        double dtheta_dax = (ax * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_day = (ay * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_daz = -sin_theta / mag;

        result.uncertainty_theta = std::sqrt(
            dtheta_dax * dtheta_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dtheta_day * dtheta_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y +
            dtheta_daz * dtheta_daz * result.uncertainty_alpha_z * result.uncertainty_alpha_z);

        double rho_sq = ax * ax + ay * ay;
        double dphi_dax = ay / std::max(rho_sq, 1e-20);
        double dphi_day = ax / std::max(rho_sq, 1e-20);

        result.uncertainty_phi = std::sqrt(
            dphi_dax * dphi_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dphi_day * dphi_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y);
    }
    else
    {
        std::cerr << "Warning: No valid points found when loading exported mesh!" << std::endl;
        result = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    }

    std::cout << "Valid exported-grid points: " << n_valid_points << " / " << (sigma1.size() * sigma2.size()) << std::endl;
    return result;
}

// Grid-based sampling (original method)
AlphaAverages compute_alpha_averages_grid(
    ThreeBodyAmplitudeModel *model,
    double mParent, double mDaug1, double mDaug2, double mDaug3,
    int nx, int ny, int reference_frame)
{
    std::cout << "\n========================================" << std::endl;
    std::cout << "Method 2: Uniform Grid Sampling" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Using " << nx << " x " << ny << " = " << (nx * ny) << " grid points..." << std::endl;

    // Phase space limits
    double s23_min = pow(mDaug2 + mDaug3, 2);
    double s23_max = pow(mParent - mDaug1, 2);
    double s13_min = pow(mDaug1 + mDaug3, 2);
    double s13_max = pow(mParent - mDaug2, 2);

    double sum_alpha_x_times_intensity = 0.0;
    double sum_alpha_y_times_intensity = 0.0;
    double sum_alpha_z_times_intensity = 0.0;
    double sum_alpha_norm_times_intensity = 0.0;
    double sum_alpha_norm_sq_times_intensity = 0.0;
    double sum_intensity = 0.0;
    // For computing uncertainties
    double sum_alpha_x_sq_times_intensity = 0.0;
    double sum_alpha_y_sq_times_intensity = 0.0;
    double sum_alpha_z_sq_times_intensity = 0.0;
    int n_valid_points = 0;

    // Loop over phase space grid
    for (int i = 1; i <= nx; ++i)
    {
        double s23 = s23_min + (i - 0.5) * (s23_max - s23_min) / nx;

        for (int j = 1; j <= ny; ++j)
        {
            double s13 = s13_min + (j - 0.5) * (s13_max - s13_min) / ny;

            MandelstamTuple sigma = invariants(mDaug1, mDaug2, mDaug3, mParent, s13, s23);
            double s12 = sigma[2];
            MandelstamTuple sigma_calc = {s23, s13, s12};

            // Compute intensity and polarimetry
            double intensity = model->intensity(sigma_calc, reference_frame);

            // Skip NaN or non-positive intensities
            if (std::isnan(intensity) || intensity <= 0.0)
            {
                continue;
            }

            auto alpha = compute_polarimetry(sigma_calc, model, reference_frame);

            // Skip if any alpha component is NaN
            if (std::isnan(alpha[0]) || std::isnan(alpha[1]) || std::isnan(alpha[2]))
            {
                continue;
            }

            // Accumulate weighted sums
            sum_alpha_x_times_intensity += alpha[0] * intensity;
            sum_alpha_y_times_intensity += alpha[1] * intensity;
            sum_alpha_z_times_intensity += alpha[2] * intensity;

            double alpha_norm_sq = alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2];
            double alpha_norm = std::sqrt(alpha_norm_sq);
            sum_alpha_norm_times_intensity += alpha_norm * intensity;
            sum_alpha_norm_sq_times_intensity += alpha_norm_sq * intensity;

            // For uncertainty calculation
            sum_alpha_x_sq_times_intensity += alpha[0] * alpha[0] * intensity;
            sum_alpha_y_sq_times_intensity += alpha[1] * alpha[1] * intensity;
            sum_alpha_z_sq_times_intensity += alpha[2] * alpha[2] * intensity;

            sum_intensity += intensity;
            n_valid_points++;
        }
    }

    AlphaAverages result;
    if (sum_intensity > 0.0)
    {
        result.weighted_alpha_x = sum_alpha_x_times_intensity / sum_intensity;
        result.weighted_alpha_y = sum_alpha_y_times_intensity / sum_intensity;
        result.weighted_alpha_z = sum_alpha_z_times_intensity / sum_intensity;
        result.weighted_alpha_norm = std::sqrt(sum_alpha_norm_sq_times_intensity / sum_intensity);
        result.magnitude_of_mean = std::sqrt(
            result.weighted_alpha_x * result.weighted_alpha_x +
            result.weighted_alpha_y * result.weighted_alpha_y +
            result.weighted_alpha_z * result.weighted_alpha_z);
        result.n_valid_points = n_valid_points;
        result.sum_intensity = sum_intensity;

        // Compute sampling uncertainties
        double mean_alpha_norm = sum_alpha_norm_times_intensity / sum_intensity;
        double var_alpha_x = (sum_alpha_x_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_x * result.weighted_alpha_x);
        double var_alpha_y = (sum_alpha_y_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_y * result.weighted_alpha_y);
        double var_alpha_z = (sum_alpha_z_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_z * result.weighted_alpha_z);
        double var_alpha_norm = (sum_alpha_norm_sq_times_intensity / sum_intensity) -
                                (mean_alpha_norm * mean_alpha_norm);

        result.uncertainty_alpha_x = std::sqrt(std::max(0.0, var_alpha_x) / n_valid_points);
        result.uncertainty_alpha_y = std::sqrt(std::max(0.0, var_alpha_y) / n_valid_points);
        result.uncertainty_alpha_z = std::sqrt(std::max(0.0, var_alpha_z) / n_valid_points);
        result.uncertainty_alpha_norm = std::sqrt(std::max(0.0, var_alpha_norm) / n_valid_points);

        // Compute polar coordinates
        result.theta = std::acos(result.weighted_alpha_z / result.magnitude_of_mean);
        result.phi = M_PI - std::atan2(result.weighted_alpha_y, -result.weighted_alpha_x);

        // Compute uncertainties for polar coordinates using error propagation
        double ax = result.weighted_alpha_x;
        double ay = result.weighted_alpha_y;
        double az = result.weighted_alpha_z;
        double mag = result.magnitude_of_mean;
        double mag_sq = mag * mag;
        double cos_theta = az / mag;
        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        double dtheta_dax = (ax * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_day = (ay * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_daz = -sin_theta / mag;

        result.uncertainty_theta = std::sqrt(
            dtheta_dax * dtheta_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dtheta_day * dtheta_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y +
            dtheta_daz * dtheta_daz * result.uncertainty_alpha_z * result.uncertainty_alpha_z);

        double rho_sq = ax * ax + ay * ay;
        double dphi_dax = ay / std::max(rho_sq, 1e-20);
        double dphi_day = ax / std::max(rho_sq, 1e-20);

        result.uncertainty_phi = std::sqrt(
            dphi_dax * dphi_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dphi_day * dphi_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y);
    }
    else
    {
        std::cerr << "Warning: No valid phase-space points found in grid sampling!" << std::endl;
        result = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    }

    std::cout << "Valid grid points: " << n_valid_points << " / " << (nx * ny)
              << " (" << (100.0 * n_valid_points / (nx * ny)) << "%)" << std::endl;

    return result;
}

// New grid-based sampling (fixed grid with Kibble check) - adapted from lc_pol_newgrid.cpp
AlphaAverages compute_alpha_averages_grid_new(
    ThreeBodyAmplitudeModel *model,
    double mParent, double mDaug1, double mDaug2, double mDaug3,
    int nx, int ny, int reference_frame)
{
    std::cout << "\n========================================" << std::endl;
    std::cout << "Method 3: Uniform Fixed Grid with Kibble check" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Using " << nx << " x " << ny << " = " << (nx * ny) << " grid points (structured)" << std::endl;

    double s23_min = pow(mDaug2 + mDaug3, 2);
    double s23_max = pow(mParent - mDaug1, 2);
    double s13_min = pow(mDaug1 + mDaug3, 2);
    double s13_max = pow(mParent - mDaug2, 2);

    double m0_sq = mParent * mParent;
    double m1_sq = mDaug1 * mDaug1;
    double m2_sq = mDaug2 * mDaug2;
    double m3_sq = mDaug3 * mDaug3;

    double sum_alpha_x_times_intensity = 0.0;
    double sum_alpha_y_times_intensity = 0.0;
    double sum_alpha_z_times_intensity = 0.0;
    double sum_alpha_norm_times_intensity = 0.0;
    double sum_alpha_norm_sq_times_intensity = 0.0;
    double sum_intensity = 0.0;
    // For computing uncertainties
    double sum_alpha_x_sq_times_intensity = 0.0;
    double sum_alpha_y_sq_times_intensity = 0.0;
    double sum_alpha_z_sq_times_intensity = 0.0;
    int n_valid_points = 0;

    // Match lc_pol_newgrid.cpp sampling: i=0..nx (inclusive) and j=0..ny (inclusive)
    for (int i = 0; i <= nx; ++i)
    {
        // edge sampling as in lc_pol_newgrid: divide by nx (not nx-1) and use i * delta
        double s13 = s13_min + i * (s13_max - s13_min) / double(nx);

        // avoid degenerate / zero s13 that would cause division by zero below
        if (s13 <= 0.0)
            continue;

        // dynamic s23 limits for this s13 (Dalitz boundary)
        double num = (m0_sq - m2_sq - s13) * (s13 - m1_sq + m3_sq);
        double rad2 = lambda(m0_sq, s13, m2_sq);
        double rad1 = lambda(s13, m1_sq, m3_sq);
        if (rad1 < 0 || rad2 < 0)
            continue; // outside physical for this s13
        double root = std::sqrt(std::max(0.0, rad1 * rad2));

        double s23_min_dyn = m2_sq + m3_sq + (1.0 / (2.0 * s13)) * (num - root);
        double s23_max_dyn = m2_sq + m3_sq + (1.0 / (2.0 * s13)) * (num + root);

        // enforce global bounds
        s23_min_dyn = std::max(s23_min_dyn, s23_min);
        s23_max_dyn = std::min(s23_max_dyn, s23_max);
        if (!(s23_max_dyn > s23_min_dyn))
            continue;

        for (int j = 0; j <= ny; ++j)
        {
            // edge sampling in s23 within the dynamic limits (match lc_pol_newgrid)
            double s23 = s23_min_dyn + j * (s23_max_dyn - s23_min_dyn) / double(ny);

            double s12 = m0_sq + m1_sq + m2_sq + m3_sq - s13 - s23;

            // Kibble check as in lc_pol_newgrid.cpp: compute lambdas and combined kibble
            double l1 = lambda(m0_sq, m1_sq, s23);
            double l2 = lambda(m0_sq, m2_sq, s13);
            double l3 = lambda(m0_sq, m3_sq, s12);
            double kibble = lambda(l1, l2, l3);

            bool inrange = (s23 > s23_min) && (s23 < s23_max) && (s13 > s13_min) && (s13 < s13_max);
            if (!(kibble < 0.0 && inrange))
                continue;

            MandelstamTuple sigma_calc = {s23, s13, s12};

            double intensity = model->intensity(sigma_calc, reference_frame);
            if (std::isnan(intensity) || intensity <= 0.0)
                continue;

            auto alpha = compute_polarimetry(sigma_calc, model, reference_frame);
            if (std::isnan(alpha[0]) || std::isnan(alpha[1]) || std::isnan(alpha[2]))
                continue;

            sum_alpha_x_times_intensity += alpha[0] * intensity;
            sum_alpha_y_times_intensity += alpha[1] * intensity;
            sum_alpha_z_times_intensity += alpha[2] * intensity;

            double alpha_norm = std::sqrt(alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2]);
            double alpha_norm_sq = alpha_norm * alpha_norm;
            sum_alpha_norm_times_intensity += alpha_norm * intensity;
            sum_alpha_norm_sq_times_intensity += alpha_norm_sq * intensity;

            // For uncertainty calculation
            sum_alpha_x_sq_times_intensity += alpha[0] * alpha[0] * intensity;
            sum_alpha_y_sq_times_intensity += alpha[1] * alpha[1] * intensity;
            sum_alpha_z_sq_times_intensity += alpha[2] * alpha[2] * intensity;

            sum_intensity += intensity;
            n_valid_points++;
        }
    }

    AlphaAverages result;
    if (sum_intensity > 0.0)
    {
        result.weighted_alpha_x = sum_alpha_x_times_intensity / sum_intensity;
        result.weighted_alpha_y = sum_alpha_y_times_intensity / sum_intensity;
        result.weighted_alpha_z = sum_alpha_z_times_intensity / sum_intensity;
        result.weighted_alpha_norm = std::sqrt(sum_alpha_norm_sq_times_intensity / sum_intensity);
        result.magnitude_of_mean = std::sqrt(
            result.weighted_alpha_x * result.weighted_alpha_x +
            result.weighted_alpha_y * result.weighted_alpha_y +
            result.weighted_alpha_z * result.weighted_alpha_z);
        result.n_valid_points = n_valid_points;
        result.sum_intensity = sum_intensity;

        // Compute sampling uncertainties
        double mean_alpha_norm = sum_alpha_norm_times_intensity / sum_intensity;
        double var_alpha_x = (sum_alpha_x_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_x * result.weighted_alpha_x);
        double var_alpha_y = (sum_alpha_y_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_y * result.weighted_alpha_y);
        double var_alpha_z = (sum_alpha_z_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_z * result.weighted_alpha_z);
        double var_alpha_norm = (sum_alpha_norm_sq_times_intensity / sum_intensity) -
                                (mean_alpha_norm * mean_alpha_norm);

        result.uncertainty_alpha_x = std::sqrt(std::max(0.0, var_alpha_x) / n_valid_points);
        result.uncertainty_alpha_y = std::sqrt(std::max(0.0, var_alpha_y) / n_valid_points);
        result.uncertainty_alpha_z = std::sqrt(std::max(0.0, var_alpha_z) / n_valid_points);
        result.uncertainty_alpha_norm = std::sqrt(std::max(0.0, var_alpha_norm) / n_valid_points);

        // Compute polar coordinates
        result.theta = std::acos(result.weighted_alpha_z / result.magnitude_of_mean);
        result.phi = M_PI - std::atan2(result.weighted_alpha_y, -result.weighted_alpha_x);

        // Compute uncertainties for polar coordinates using error propagation
        double ax = result.weighted_alpha_x;
        double ay = result.weighted_alpha_y;
        double az = result.weighted_alpha_z;
        double mag = result.magnitude_of_mean;
        double mag_sq = mag * mag;
        double cos_theta = az / mag;
        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        double dtheta_dax = (ax * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_day = (ay * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_daz = -sin_theta / mag;

        result.uncertainty_theta = std::sqrt(
            dtheta_dax * dtheta_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dtheta_day * dtheta_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y +
            dtheta_daz * dtheta_daz * result.uncertainty_alpha_z * result.uncertainty_alpha_z);

        double rho_sq = ax * ax + ay * ay;
        double dphi_dax = ay / std::max(rho_sq, 1e-20);
        double dphi_day = ax / std::max(rho_sq, 1e-20);

        result.uncertainty_phi = std::sqrt(
            dphi_dax * dphi_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dphi_day * dphi_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y);
    }
    else
    {
        std::cerr << "Warning: No valid phase-space points found in new grid sampling!" << std::endl;
        result = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    }

    std::cout << "Valid new-grid points: " << n_valid_points << " / " << (nx * ny)
              << " (" << (100.0 * n_valid_points / (nx * ny)) << "% if full rectangle considered)" << std::endl;

    return result;
}

// Grid-based sampling that matches Python's generate_meshgrid_sample
// (numpy.linspace with endpoints included -> points at k*(max-min)/(N-1) for k=0..N-1)
AlphaAverages compute_alpha_averages_grid_python(
    ThreeBodyAmplitudeModel *model,
    double mParent, double mDaug1, double mDaug2, double mDaug3,
    int nx, int ny, int reference_frame)
{
    std::cout << "\n========================================" << std::endl;
    std::cout << "Method 4: Python-style meshgrid sampling (linspace endpoints)" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Using " << nx << " x " << ny << " = " << (nx * ny) << " grid points (mesh nodes)" << std::endl;

    double s23_min = pow(mDaug2 + mDaug3, 2);
    double s23_max = pow(mParent - mDaug1, 2);
    double s13_min = pow(mDaug1 + mDaug3, 2);
    double s13_max = pow(mParent - mDaug2, 2);

    double sum_alpha_x_times_intensity = 0.0;
    double sum_alpha_y_times_intensity = 0.0;
    double sum_alpha_z_times_intensity = 0.0;
    double sum_alpha_norm_sq_times_intensity = 0.0;
    double sum_intensity = 0.0;
    // For computing uncertainties
    double sum_alpha_x_sq_times_intensity = 0.0;
    double sum_alpha_y_sq_times_intensity = 0.0;
    double sum_alpha_z_sq_times_intensity = 0.0;
    double sum_alpha_norm_fourth_times_intensity = 0.0;
    int n_valid_points = 0;

    // If nx or ny == 1 handle division carefully (match numpy.linspace behavior)
    double denom_x = (nx > 1) ? double(nx - 1) : 1.0;
    double denom_y = (ny > 1) ? double(ny - 1) : 1.0;

    for (int i = 0; i < nx; ++i)
    {
        double s23 = s23_min + i * (s23_max - s23_min) / denom_x; // matches linspace(..., num=nx)

        for (int j = 0; j < ny; ++j)
        {
            double s13 = s13_min + j * (s13_max - s13_min) / denom_y; // matches linspace(..., num=ny)

            // compute the third invariant consistently with other code
            double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

            // Apply physical phase-space check using same function as elsewhere
            if (!is_within_phasespace(s12, s23, mParent, mDaug1, mDaug2, mDaug3))
                continue;

            MandelstamTuple sigma_calc = {s23, s13, s12};

            double intensity = model->intensity(sigma_calc, reference_frame);
            if (std::isnan(intensity) || intensity <= 0.0)
                continue;

            auto alpha = compute_polarimetry(sigma_calc, model, reference_frame);
            if (std::isnan(alpha[0]) || std::isnan(alpha[1]) || std::isnan(alpha[2]))
                continue;

            sum_alpha_x_times_intensity += alpha[0] * intensity;
            sum_alpha_y_times_intensity += alpha[1] * intensity;
            sum_alpha_z_times_intensity += alpha[2] * intensity;

            double alpha_norm_sq = alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2];
            sum_alpha_norm_sq_times_intensity += alpha_norm_sq * intensity;

            // For uncertainty calculation
            sum_alpha_x_sq_times_intensity += alpha[0] * alpha[0] * intensity;
            sum_alpha_y_sq_times_intensity += alpha[1] * alpha[1] * intensity;
            sum_alpha_z_sq_times_intensity += alpha[2] * alpha[2] * intensity;
            sum_alpha_norm_fourth_times_intensity += alpha_norm_sq * alpha_norm_sq * intensity;

            sum_intensity += intensity;
            n_valid_points++;
        }
    }

    AlphaAverages result;
    if (sum_intensity > 0.0)
    {
        result.weighted_alpha_x = sum_alpha_x_times_intensity / sum_intensity;
        result.weighted_alpha_y = sum_alpha_y_times_intensity / sum_intensity;
        result.weighted_alpha_z = sum_alpha_z_times_intensity / sum_intensity;
        result.weighted_alpha_norm = std::sqrt(sum_alpha_norm_sq_times_intensity / sum_intensity);
        result.magnitude_of_mean = std::sqrt(
            result.weighted_alpha_x * result.weighted_alpha_x +
            result.weighted_alpha_y * result.weighted_alpha_y +
            result.weighted_alpha_z * result.weighted_alpha_z);
        result.n_valid_points = n_valid_points;
        result.sum_intensity = sum_intensity;

        // Compute sampling uncertainties
        double var_alpha_x = (sum_alpha_x_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_x * result.weighted_alpha_x);
        double var_alpha_y = (sum_alpha_y_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_y * result.weighted_alpha_y);
        double var_alpha_z = (sum_alpha_z_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_z * result.weighted_alpha_z);
        double var_alpha_norm = (sum_alpha_norm_fourth_times_intensity / sum_intensity) -
                                (result.weighted_alpha_norm * result.weighted_alpha_norm);

        result.uncertainty_alpha_x = std::sqrt(std::max(0.0, var_alpha_x) / n_valid_points);
        result.uncertainty_alpha_y = std::sqrt(std::max(0.0, var_alpha_y) / n_valid_points);
        result.uncertainty_alpha_z = std::sqrt(std::max(0.0, var_alpha_z) / n_valid_points);
        result.uncertainty_alpha_norm = std::sqrt(std::max(0.0, var_alpha_norm) / n_valid_points);

        // Compute polar coordinates
        result.theta = std::acos(result.weighted_alpha_z / result.magnitude_of_mean);
        result.phi = M_PI - std::atan2(result.weighted_alpha_y, -result.weighted_alpha_x);

        // Compute uncertainties for polar coordinates using error propagation
        double ax = result.weighted_alpha_x;
        double ay = result.weighted_alpha_y;
        double az = result.weighted_alpha_z;
        double mag = result.magnitude_of_mean;
        double mag_sq = mag * mag;
        double cos_theta = az / mag;
        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        double dtheta_dax = (ax * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_day = (ay * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_daz = -sin_theta / mag;

        result.uncertainty_theta = std::sqrt(
            dtheta_dax * dtheta_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dtheta_day * dtheta_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y +
            dtheta_daz * dtheta_daz * result.uncertainty_alpha_z * result.uncertainty_alpha_z);

        double rho_sq = ax * ax + ay * ay;
        double dphi_dax = ay / std::max(rho_sq, 1e-20);
        double dphi_day = ax / std::max(rho_sq, 1e-20);

        result.uncertainty_phi = std::sqrt(
            dphi_dax * dphi_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dphi_day * dphi_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y);
    }
    else
    {
        std::cerr << "Warning: No valid phase-space points found in Python-style grid sampling!" << std::endl;
        result = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    }

    std::cout << "Valid python-grid points: " << n_valid_points << " / " << (nx * ny)
              << " (" << (100.0 * n_valid_points / (nx * ny)) << "% where full rectangle considered)" << std::endl;

    return result;
}

// Method like xic_pol_models.cpp: Fixed grid with TH2D bin centers + alpha_sum.C weighted averaging
// This combines:
// - Grid generation from xic_pol_models.cpp (TH2D with GetBinCenter)
// - Weighted averaging from alpha_sum.C (sum over histogram bins with intensity weights)
AlphaAverages compute_alpha_averages_xic_method(
    ThreeBodyAmplitudeModel *model,
    double mParent, double mDaug1, double mDaug2, double mDaug3,
    int nx, int ny, int reference_frame)
{
    std::cout << "\n========================================" << std::endl;
    std::cout << "Method 5: Xic-style (TH2D bin centers + weighted averaging)" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Using " << nx << " x " << ny << " = " << (nx * ny) << " grid points (TH2D bin centers)" << std::endl;

    // Phase space limits
    double s23_min = pow(mDaug2 + mDaug3, 2);
    double s23_max = pow(mParent - mDaug1, 2);
    double s13_min = pow(mDaug1 + mDaug3, 2);
    double s13_max = pow(mParent - mDaug2, 2);

    // Create dummy TH2D to get bin centers (like in xic_pol_models.cpp)
    // Note: TH2D uses (x_min, x_max, nbins) where bins go from 1 to nbins
    TH2D *hDummy = new TH2D("hDummy", "Dummy", nx, s23_min, s23_max, ny, s13_min, s13_max);

    double sum_alpha_x_times_intensity = 0.0;
    double sum_alpha_y_times_intensity = 0.0;
    double sum_alpha_z_times_intensity = 0.0;
    double sum_alpha_norm_sq_times_intensity = 0.0;
    double sum_intensity = 0.0;
    
    // For computing uncertainties
    double sum_alpha_x_sq_times_intensity = 0.0;
    double sum_alpha_y_sq_times_intensity = 0.0;
    double sum_alpha_z_sq_times_intensity = 0.0;
    int n_valid_points = 0;

    // Loop over bins (like in xic_pol_models.cpp and alpha_sum.C)
    for (int i = 1; i <= hDummy->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hDummy->GetNbinsY(); ++j)
        {
            double s23 = hDummy->GetXaxis()->GetBinCenter(i);
            double s13 = hDummy->GetYaxis()->GetBinCenter(j);
            double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

            // Kibble check (like in xic_pol_models.cpp)
            double m0_sq = mParent * mParent;
            double m1_sq = mDaug1 * mDaug1;
            double m2_sq = mDaug2 * mDaug2;
            double m3_sq = mDaug3 * mDaug3;

            double l1 = lambda(m0_sq, m1_sq, s23);
            double l2 = lambda(m0_sq, m2_sq, s13);
            double l3 = lambda(m0_sq, m3_sq, s12);
            double kibble = lambda(l1, l2, l3);

            // Inrange check
            bool inrange = (s23 > s23_min) && (s23 < s23_max) &&
                           (s13 > s13_min) && (s13 < s13_max);

            // Skip if not physical
            if (!(kibble < 0.0 && inrange))
            {
                continue;
            }

            // Use the same ordering as xic_pol_models: {s23, s13, s12}
            MandelstamTuple sigma_calc = {s23, s13, s12};

            // Compute intensity and polarimetry
            double intensity = model->intensity(sigma_calc, reference_frame);

            // Skip NaN or non-positive intensities
            if (std::isnan(intensity) || intensity <= 0.0)
            {
                continue;
            }

            auto alpha = compute_polarimetry(sigma_calc, model, reference_frame);

            // Skip if any alpha component is NaN
            if (std::isnan(alpha[0]) || std::isnan(alpha[1]) || std::isnan(alpha[2]))
            {
                continue;
            }

            // Accumulate weighted sums (like in alpha_sum.C)
            sum_alpha_x_times_intensity += alpha[0] * intensity;
            sum_alpha_y_times_intensity += alpha[1] * intensity;
            sum_alpha_z_times_intensity += alpha[2] * intensity;

            double alpha_norm_sq = alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2];
            sum_alpha_norm_sq_times_intensity += alpha_norm_sq * intensity;

            // For uncertainty calculation
            sum_alpha_x_sq_times_intensity += alpha[0] * alpha[0] * intensity;
            sum_alpha_y_sq_times_intensity += alpha[1] * alpha[1] * intensity;
            sum_alpha_z_sq_times_intensity += alpha[2] * alpha[2] * intensity;

            sum_intensity += intensity;
            n_valid_points++;
        }
    }

    delete hDummy;

    AlphaAverages result;
    if (sum_intensity > 0.0)
    {
        result.weighted_alpha_x = sum_alpha_x_times_intensity / sum_intensity;
        result.weighted_alpha_y = sum_alpha_y_times_intensity / sum_intensity;
        result.weighted_alpha_z = sum_alpha_z_times_intensity / sum_intensity;
        result.weighted_alpha_norm = std::sqrt(sum_alpha_norm_sq_times_intensity / sum_intensity);
        result.magnitude_of_mean = std::sqrt(
            result.weighted_alpha_x * result.weighted_alpha_x +
            result.weighted_alpha_y * result.weighted_alpha_y +
            result.weighted_alpha_z * result.weighted_alpha_z);
        result.n_valid_points = n_valid_points;
        result.sum_intensity = sum_intensity;

        // Compute sampling uncertainties
        double var_alpha_x = (sum_alpha_x_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_x * result.weighted_alpha_x);
        double var_alpha_y = (sum_alpha_y_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_y * result.weighted_alpha_y);
        double var_alpha_z = (sum_alpha_z_sq_times_intensity / sum_intensity) -
                             (result.weighted_alpha_z * result.weighted_alpha_z);

        result.uncertainty_alpha_x = std::sqrt(std::max(0.0, var_alpha_x) / n_valid_points);
        result.uncertainty_alpha_y = std::sqrt(std::max(0.0, var_alpha_y) / n_valid_points);
        result.uncertainty_alpha_z = std::sqrt(std::max(0.0, var_alpha_z) / n_valid_points);
        result.uncertainty_alpha_norm = 0.0; // Simplified - can be computed if needed

        // Compute polar coordinates
        result.theta = std::acos(result.weighted_alpha_z / result.magnitude_of_mean);
        result.phi = M_PI - std::atan2(result.weighted_alpha_y, -result.weighted_alpha_x);

        // Compute uncertainties for polar coordinates using error propagation
        double ax = result.weighted_alpha_x;
        double ay = result.weighted_alpha_y;
        double az = result.weighted_alpha_z;
        double mag = result.magnitude_of_mean;
        double mag_sq = mag * mag;
        double cos_theta = az / mag;
        double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));

        double dtheta_dax = (ax * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_day = (ay * az) / (mag_sq * std::max(sin_theta, 1e-10) * mag);
        double dtheta_daz = -sin_theta / mag;

        result.uncertainty_theta = std::sqrt(
            dtheta_dax * dtheta_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dtheta_day * dtheta_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y +
            dtheta_daz * dtheta_daz * result.uncertainty_alpha_z * result.uncertainty_alpha_z);

        double rho_sq = ax * ax + ay * ay;
        double dphi_dax = ay / std::max(rho_sq, 1e-20);
        double dphi_day = ax / std::max(rho_sq, 1e-20);

        result.uncertainty_phi = std::sqrt(
            dphi_dax * dphi_dax * result.uncertainty_alpha_x * result.uncertainty_alpha_x +
            dphi_day * dphi_day * result.uncertainty_alpha_y * result.uncertainty_alpha_y);
    }
    else
    {
        std::cerr << "Warning: No valid phase-space points found in Xic-style grid sampling!" << std::endl;
        result = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    }

    std::cout << "Valid Xic-grid points: " << n_valid_points << " / " << (nx * ny)
              << " (" << (100.0 * n_valid_points / (nx * ny)) << "%)" << std::endl;

    return result;
}

void print_results(const AlphaAverages &result, const std::string &method_name)
{
    std::cout << "\n========================================" << std::endl;
    std::cout << "Results: " << method_name << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Number of valid points: " << result.n_valid_points << std::endl;
    std::cout << "Total intensity (sum of weights): " << result.sum_intensity << std::endl;
    std::cout << std::endl;
    std::cout << "  <alpha_x> = " << result.weighted_alpha_x << " ± " << result.uncertainty_alpha_x << std::endl;
    std::cout << "  <alpha_y> = " << result.weighted_alpha_y << " ± " << result.uncertainty_alpha_y << std::endl;
    std::cout << "  <alpha_z> = " << result.weighted_alpha_z << " ± " << result.uncertainty_alpha_z << std::endl;
    std::cout << "  <|alpha|> = " << result.weighted_alpha_norm << " ± " << result.uncertainty_alpha_norm << " (RMS of |alpha|)" << std::endl;
    std::cout << "  |<alpha>| = " << result.magnitude_of_mean << " (magnitude of <alpha>)" << std::endl;
    std::cout << std::endl;
    std::cout << "  <alpha_x> = " << (result.weighted_alpha_x * 1e3) << " ± " << (result.uncertainty_alpha_x * 1e3) << " × 10^-3" << std::endl;
    std::cout << "  <alpha_y> = " << (result.weighted_alpha_y * 1e3) << " ± " << (result.uncertainty_alpha_y * 1e3) << " × 10^-3" << std::endl;
    std::cout << "  <alpha_z> = " << (result.weighted_alpha_z * 1e3) << " ± " << (result.uncertainty_alpha_z * 1e3) << " × 10^-3" << std::endl;
    std::cout << "  <|alpha|> = " << (result.weighted_alpha_norm * 1e3) << " ± " << (result.uncertainty_alpha_norm * 1e3) << " × 10^-3 (RMS)" << std::endl;
    std::cout << "  |<alpha>| = " << (result.magnitude_of_mean * 1e3) << " × 10^-3" << std::endl;
    std::cout << std::endl;
    std::cout << "Polar coordinates:" << std::endl;
    std::cout << "  θ(α) = " << result.theta << " ± " << result.uncertainty_theta << " rad = "
              << (result.theta / M_PI) << " ± " << (result.uncertainty_theta / M_PI) << " π = "
              << (result.theta * 180.0 / M_PI) << " ± " << (result.uncertainty_theta * 180.0 / M_PI) << "°" << std::endl;
    std::cout << "  φ(α) = " << result.phi << " ± " << result.uncertainty_phi << " rad = "
              << (result.phi / M_PI) << " ± " << (result.uncertainty_phi / M_PI) << " π = "
              << (result.phi * 180.0 / M_PI) << " ± " << (result.uncertainty_phi * 180.0 / M_PI) << "°" << std::endl;

    // LaTeX Output
    std::cout << "\nLaTeX Output:" << std::endl;
    std::cout << "$\\overline{\\alpha}_x = " << std::fixed << std::setprecision(1) << std::showpos
              << (result.weighted_alpha_x * 1e3) << " \\pm " << std::noshowpos << (result.uncertainty_alpha_x * 1e3) << " \\times 10^{-3}$" << std::endl;
    std::cout << "$\\overline{\\alpha}_y = " << std::showpos << (result.weighted_alpha_y * 1e3) << " \\pm " << std::noshowpos << (result.uncertainty_alpha_y * 1e3) << " \\times 10^{-3}$" << std::endl;
    std::cout << "$\\overline{\\alpha}_z = " << std::showpos << (result.weighted_alpha_z * 1e3) << " \\pm " << std::noshowpos << (result.uncertainty_alpha_z * 1e3) << " \\times 10^{-3}$" << std::endl;
    std::cout << "$\\overline{|\\alpha|} = " << std::noshowpos << (result.weighted_alpha_norm * 1e3)
              << " \\pm " << (result.uncertainty_alpha_norm * 1e3) << " \\times 10^{-3}$" << std::endl;
    std::cout << "$\\theta(\\vec{\\alpha}) = " << std::fixed << std::setprecision(3)
              << result.theta << " \\pm " << result.uncertainty_theta << "\\,\\mathrm{rad} = "
              << (result.theta / M_PI) << " \\pm " << (result.uncertainty_theta / M_PI) << "\\pi = "
              << (result.theta * 180.0 / M_PI) << " \\pm " << (result.uncertainty_theta * 180.0 / M_PI) << "^\\circ$" << std::endl;
    std::cout << "$\\phi(\\vec{\\alpha}) = " << result.phi << " \\pm " << result.uncertainty_phi << "\\,\\mathrm{rad} = "
              << (result.phi / M_PI) << " \\pm " << (result.uncertainty_phi / M_PI) << "\\pi = "
              << (result.phi * 180.0 / M_PI) << " ± " << (result.uncertainty_phi * 180.0 / M_PI) << "^\\circ$" << std::endl;
}

int main(int argc, char const *argv[])
{
    std::cout << "========================================" << std::endl;
    std::cout << "Lambda_c -> p K pi Polarimetry Analysis" << std::endl;
    std::cout << "========================================" << std::endl;

    // std::string jsonFilePath = "../data/lc2pkpi_minL copy.json";
    std::string jsonFilePath = "../data/lc2pkpi_minL.json";
    // std::string jsonFilePath = "json/lc2ppik-lhcb-2683025(1).json";

    // JSON-Datei laden
    std::ifstream file(jsonFilePath);
    if (!file)
    {
        std::cerr << "Error: Could not open " << jsonFilePath << std::endl;
        return 1;
    }

    json decayData;
    try
    {
        file >> decayData;
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error parsing JSON file: " << e.what() << std::endl;
        return 1;
    }

    std::cout << "Loaded decay data from JSON file" << std::endl;

    // Create decay model
    EvtThreeBodyDecays decayer;
    auto model = decayer.createDecayModel(decayData, false);
    std::cout << "Decay model created successfully" << std::endl;

    // Extract masses
    nlohmann::json decDescription;
    for (const auto &dist : decayData["distributions"])
    {
        if (dist["name"] == "default_model")
        {
            decDescription = dist["decay_description"];
            break;
        }
    }

    auto final_state = decDescription["kinematics"]["final_state"];
    auto initial_state = decDescription["kinematics"]["initial_state"];

    double mParent = initial_state["mass"];
    double mDaug1 = final_state[0]["mass"]; // p
    double mDaug2 = final_state[1]["mass"]; // pi
    double mDaug3 = final_state[2]["mass"]; // K

    std::cout << "\nMasses: Lambda_c = " << mParent << " GeV"
              << ", p = " << mDaug1 << " GeV"
              << ", pi = " << mDaug2 << " GeV"
              << ", K = " << mDaug3 << " GeV" << std::endl;

    int reference_frame = 1; // pK in rest frame

    // Method 1: Monte Carlo phase space sampling (matching Python)
    int n_events = 100000; // Same as Python
    unsigned int seed = 0; // Same as Python
    AlphaAverages mc_result = compute_alpha_averages_mc(
        model.get(), mParent, mDaug1, mDaug2, mDaug3, n_events, reference_frame, seed);
    print_results(mc_result, "Monte Carlo Sampling");

    // Method 2: Uniform grid sampling (original method)
    int nx = 100;
    int ny = 100;
    AlphaAverages grid_result = compute_alpha_averages_grid(
        model.get(), mParent, mDaug1, mDaug2, mDaug3, nx, ny, reference_frame);
    print_results(grid_result, "Uniform Grid Sampling");

    // New fixed-grid method (with Kibble check / per-s13 dynamic s23 limits)
    AlphaAverages new_grid_result = compute_alpha_averages_grid_new(
        model.get(), mParent, mDaug1, mDaug2, mDaug3, nx, ny, reference_frame);
    print_results(new_grid_result, "Uniform Grid Sampling (new)");

    // Method 4: Python-style meshgrid sampling (linspace endpoints)
    AlphaAverages python_grid_result = compute_alpha_averages_grid_python(
        model.get(), mParent, mDaug1, mDaug2, mDaug3, nx, ny, reference_frame);
    print_results(python_grid_result, "Python-style meshgrid sampling");

    // Method 5: Xic-style (TH2D bin centers + weighted averaging like alpha_sum.C)
    AlphaAverages xic_result = compute_alpha_averages_xic_method(
        model.get(), mParent, mDaug1, mDaug2, mDaug3, nx, ny, reference_frame);
    print_results(xic_result, "Xic-style TH2D + weighted averaging");

    // Optional: If user provides a JSON export from the notebook (export_polarimetry_field),
    // compute averages on those exact nodes for a byte-for-byte comparison.
    AlphaAverages exported_grid_result = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    bool exported_present = false;
    if (argc > 1)
    {
        std::string export_file = argv[1];
        std::cout << "\nReading export file: " << export_file << std::endl;
        try
        {
            exported_grid_result = compute_alpha_averages_from_export(export_file, model.get(), mParent, mDaug1, mDaug2, mDaug3, reference_frame);
            print_results(exported_grid_result, "Notebook-exported mesh sampling (from JSON)");
            exported_present = true;
        }
        catch (const std::exception &e)
        {
            std::cerr << "Error loading exported mesh: " << e.what() << std::endl;
        }
    }

    // Comparison
    std::cout << "\n========================================" << std::endl;
    std::cout << "Comparison of Methods" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << std::fixed << std::setprecision(4);
    std::cout << "Difference in <alpha_x>: " << std::showpos << ((mc_result.weighted_alpha_x - grid_result.weighted_alpha_x) * 1e3) << " × 10^-3" << std::endl;
    std::cout << "Difference in <alpha_y>: " << ((mc_result.weighted_alpha_y - grid_result.weighted_alpha_y) * 1e3) << " × 10^-3" << std::endl;
    std::cout << "Difference in <alpha_z>: " << ((mc_result.weighted_alpha_z - grid_result.weighted_alpha_z) * 1e3) << " × 10^-3" << std::endl;
    std::cout << "Difference in |<alpha>|: " << std::noshowpos << ((mc_result.magnitude_of_mean - grid_result.magnitude_of_mean) * 1e3) << " × 10^-3" << std::endl;

    // Save results to JSON
    json output;
    output["decay"] = "Lambda_c -> p K- pi+";
    output["reference_subsystem"] = reference_frame;
    output["monte_carlo"] = {
        {"method", "Monte Carlo phase space sampling (matching Python)"},
        {"n_events", n_events},
        {"seed", seed},
        {"n_valid_points", mc_result.n_valid_points},
        {"sum_intensity", mc_result.sum_intensity},
        {"weighted_alpha_x", mc_result.weighted_alpha_x},
        {"weighted_alpha_y", mc_result.weighted_alpha_y},
        {"weighted_alpha_z", mc_result.weighted_alpha_z},
        {"weighted_alpha_norm", mc_result.weighted_alpha_norm},
        {"magnitude_of_mean_alpha", mc_result.magnitude_of_mean},
        {"uncertainty_alpha_x", mc_result.uncertainty_alpha_x},
        {"uncertainty_alpha_y", mc_result.uncertainty_alpha_y},
        {"uncertainty_alpha_z", mc_result.uncertainty_alpha_z},
        {"uncertainty_alpha_norm", mc_result.uncertainty_alpha_norm},
        {"theta_rad", mc_result.theta},
        {"theta_pi", mc_result.theta / M_PI},
        {"theta_deg", mc_result.theta * 180.0 / M_PI},
        {"phi_rad", mc_result.phi},
        {"phi_pi", mc_result.phi / M_PI},
        {"phi_deg", mc_result.phi * 180.0 / M_PI},
        {"uncertainty_theta_rad", mc_result.uncertainty_theta},
        {"uncertainty_theta_pi", mc_result.uncertainty_theta / M_PI},
        {"uncertainty_theta_deg", mc_result.uncertainty_theta * 180.0 / M_PI},
        {"uncertainty_phi_rad", mc_result.uncertainty_phi},
        {"uncertainty_phi_pi", mc_result.uncertainty_phi / M_PI},
        {"uncertainty_phi_deg", mc_result.uncertainty_phi * 180.0 / M_PI}};
    output["grid"] = {
        {"method", "Uniform grid sampling"},
        {"nx", nx},
        {"ny", ny},
        {"n_valid_points", grid_result.n_valid_points},
        {"sum_intensity", grid_result.sum_intensity},
        {"weighted_alpha_x", grid_result.weighted_alpha_x},
        {"weighted_alpha_y", grid_result.weighted_alpha_y},
        {"weighted_alpha_z", grid_result.weighted_alpha_z},
        {"weighted_alpha_norm", grid_result.weighted_alpha_norm},
        {"magnitude_of_mean_alpha", grid_result.magnitude_of_mean},
        {"uncertainty_alpha_x", grid_result.uncertainty_alpha_x},
        {"uncertainty_alpha_y", grid_result.uncertainty_alpha_y},
        {"uncertainty_alpha_z", grid_result.uncertainty_alpha_z},
        {"uncertainty_alpha_norm", grid_result.uncertainty_alpha_norm},
        {"theta_rad", grid_result.theta},
        {"theta_pi", grid_result.theta / M_PI},
        {"theta_deg", grid_result.theta * 180.0 / M_PI},
        {"phi_rad", grid_result.phi},
        {"phi_pi", grid_result.phi / M_PI},
        {"phi_deg", grid_result.phi * 180.0 / M_PI},
        {"uncertainty_theta_rad", grid_result.uncertainty_theta},
        {"uncertainty_theta_pi", grid_result.uncertainty_theta / M_PI},
        {"uncertainty_theta_deg", grid_result.uncertainty_theta * 180.0 / M_PI},
        {"uncertainty_phi_rad", grid_result.uncertainty_phi},
        {"uncertainty_phi_pi", grid_result.uncertainty_phi / M_PI},
        {"uncertainty_phi_deg", grid_result.uncertainty_phi * 180.0 / M_PI}};
    output["grid_new"] = {
        {"method", "Uniform fixed-grid with Kibble check (lc_pol_newgrid style)"},
        {"nx", nx},
        {"ny", ny},
        {"n_valid_points", new_grid_result.n_valid_points},
        {"sum_intensity", new_grid_result.sum_intensity},
        {"weighted_alpha_x", new_grid_result.weighted_alpha_x},
        {"weighted_alpha_y", new_grid_result.weighted_alpha_y},
        {"weighted_alpha_z", new_grid_result.weighted_alpha_z},
        {"weighted_alpha_norm", new_grid_result.weighted_alpha_norm},
        {"magnitude_of_mean_alpha", new_grid_result.magnitude_of_mean},
        {"uncertainty_alpha_x", new_grid_result.uncertainty_alpha_x},
        {"uncertainty_alpha_y", new_grid_result.uncertainty_alpha_y},
        {"uncertainty_alpha_z", new_grid_result.uncertainty_alpha_z},
        {"uncertainty_alpha_norm", new_grid_result.uncertainty_alpha_norm},
        {"theta_rad", new_grid_result.theta},
        {"theta_pi", new_grid_result.theta / M_PI},
        {"theta_deg", new_grid_result.theta * 180.0 / M_PI},
        {"phi_rad", new_grid_result.phi},
        {"phi_pi", new_grid_result.phi / M_PI},
        {"phi_deg", new_grid_result.phi * 180.0 / M_PI},
        {"uncertainty_theta_rad", new_grid_result.uncertainty_theta},
        {"uncertainty_theta_pi", new_grid_result.uncertainty_theta / M_PI},
        {"uncertainty_theta_deg", new_grid_result.uncertainty_theta * 180.0 / M_PI},
        {"uncertainty_phi_rad", new_grid_result.uncertainty_phi},
        {"uncertainty_phi_pi", new_grid_result.uncertainty_phi / M_PI},
        {"uncertainty_phi_deg", new_grid_result.uncertainty_phi * 180.0 / M_PI}};
    output["python_grid"] = {
        {"method", "Python generate_meshgrid_sample (linspace endpoints)"},
        {"nx", nx},
        {"ny", ny},
        {"n_valid_points", python_grid_result.n_valid_points},
        {"sum_intensity", python_grid_result.sum_intensity},
        {"weighted_alpha_x", python_grid_result.weighted_alpha_x},
        {"weighted_alpha_y", python_grid_result.weighted_alpha_y},
        {"weighted_alpha_z", python_grid_result.weighted_alpha_z},
        {"weighted_alpha_norm", python_grid_result.weighted_alpha_norm},
        {"magnitude_of_mean_alpha", python_grid_result.magnitude_of_mean},
        {"uncertainty_alpha_x", python_grid_result.uncertainty_alpha_x},
        {"uncertainty_alpha_y", python_grid_result.uncertainty_alpha_y},
        {"uncertainty_alpha_z", python_grid_result.uncertainty_alpha_z},
        {"uncertainty_alpha_norm", python_grid_result.uncertainty_alpha_norm},
        {"theta_rad", python_grid_result.theta},
        {"theta_pi", python_grid_result.theta / M_PI},
        {"theta_deg", python_grid_result.theta * 180.0 / M_PI},
        {"phi_rad", python_grid_result.phi},
        {"phi_pi", python_grid_result.phi / M_PI},
        {"phi_deg", python_grid_result.phi * 180.0 / M_PI},
        {"uncertainty_theta_rad", python_grid_result.uncertainty_theta},
        {"uncertainty_theta_pi", python_grid_result.uncertainty_theta / M_PI},
        {"uncertainty_theta_deg", python_grid_result.uncertainty_theta * 180.0 / M_PI},
        {"uncertainty_phi_rad", python_grid_result.uncertainty_phi},
        {"uncertainty_phi_pi", python_grid_result.uncertainty_phi / M_PI},
        {"uncertainty_phi_deg", python_grid_result.uncertainty_phi * 180.0 / M_PI}};
    output["comment"] = "Both methods use: nansum(alpha * intensity) / nansum(intensity)";

    if (exported_present)
    {
        output["exported_grid"] = {
            {"method", "Notebook-exported mesh (loaded from JSON)"},
            {"n_valid_points", exported_grid_result.n_valid_points},
            {"sum_intensity", exported_grid_result.sum_intensity},
            {"weighted_alpha_x", exported_grid_result.weighted_alpha_x},
            {"weighted_alpha_y", exported_grid_result.weighted_alpha_y},
            {"weighted_alpha_z", exported_grid_result.weighted_alpha_z},
            {"weighted_alpha_norm", exported_grid_result.weighted_alpha_norm},
            {"magnitude_of_mean_alpha", exported_grid_result.magnitude_of_mean},
            {"uncertainty_alpha_x", exported_grid_result.uncertainty_alpha_x},
            {"uncertainty_alpha_y", exported_grid_result.uncertainty_alpha_y},
            {"uncertainty_alpha_z", exported_grid_result.uncertainty_alpha_z},
            {"uncertainty_alpha_norm", exported_grid_result.uncertainty_alpha_norm},
            {"theta_rad", exported_grid_result.theta},
            {"theta_pi", exported_grid_result.theta / M_PI},
            {"theta_deg", exported_grid_result.theta * 180.0 / M_PI},
            {"phi_rad", exported_grid_result.phi},
            {"phi_pi", exported_grid_result.phi / M_PI},
            {"phi_deg", exported_grid_result.phi * 180.0 / M_PI},
            {"uncertainty_theta_rad", exported_grid_result.uncertainty_theta},
            {"uncertainty_theta_pi", exported_grid_result.uncertainty_theta / M_PI},
            {"uncertainty_theta_deg", exported_grid_result.uncertainty_theta * 180.0 / M_PI},
            {"uncertainty_phi_rad", exported_grid_result.uncertainty_phi},
            {"uncertainty_phi_pi", exported_grid_result.uncertainty_phi / M_PI},
            {"uncertainty_phi_deg", exported_grid_result.uncertainty_phi * 180.0 / M_PI}};
    }

    std::string output_filename = "lc_alpha_averages.json";
    std::ofstream output_file(output_filename);
    if (!output_file)
    {
        std::cerr << "Warning: Could not open output file: " << output_filename << std::endl;
    }
    else
    {
        output_file << output.dump(2) << std::endl;
        output_file.close();
        std::cout << "\nResults saved to: " << output_filename << std::endl;
    }

    return 0;
}
