#include "EvtGenModels/EvtThreeBodyDecays.hh"
#include "ThreeBodyAmplitudeModel.hh"
#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <iomanip>
#include <string>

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

int main(int argc, char const *argv[])
{
    std::cout << "========================================" << std::endl;
    std::cout << "Lambda_c -> p K pi Polarimetry Analysis" << std::endl;
    std::cout << "========================================" << std::endl;

    std::string jsonFilePath = "../data/lc2ppik-lhcb-2683025_minL.json";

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
    auto model = decayer.createDecayModel(decayData);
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

    // Phase space limits
    double s23_min = pow(mDaug2 + mDaug3, 2);
    double s23_max = pow(mParent - mDaug1, 2);
    double s13_min = pow(mDaug1 + mDaug3, 2);
    double s13_max = pow(mParent - mDaug2, 2);

    int nx = 100;
    int ny = 100;
    int reference_frame = 1; // pK in rest frame

    std::cout << "\nCalculating polarimetry on " << nx << " x " << ny << " grid..." << std::endl;

    // Berechne gewichtete Mittelwerte über den Phasenraum
    double weighted_alpha_x = 0.0;
    double weighted_alpha_y = 0.0;
    double weighted_alpha_z = 0.0;
    double weighted_alpha_norm_sq = 0.0;
    double total_weight = 0.0;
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

            double intensity = model->intensity(sigma_calc, reference_frame);

            if (intensity > 0.0 && !std::isnan(intensity))
            {
                auto alpha = compute_polarimetry(sigma_calc, model.get(), reference_frame);

                if (!std::isnan(alpha[0]) && !std::isnan(alpha[1]) && !std::isnan(alpha[2]))
                {
                    double weight = intensity;

                    weighted_alpha_x += alpha[0] * weight;
                    weighted_alpha_y += alpha[1] * weight;
                    weighted_alpha_z += alpha[2] * weight;

                    double alpha_norm_sq = alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2];
                    weighted_alpha_norm_sq += alpha_norm_sq * weight;

                    total_weight += weight;
                    n_valid_points++;
                }
            }
        }
    }

    if (total_weight <= 0.0)
    {
        std::cerr << "Error: No valid phase-space points found!" << std::endl;
        return 1;
    }

    // Normalisieren
    weighted_alpha_x /= total_weight;
    weighted_alpha_y /= total_weight;
    weighted_alpha_z /= total_weight;
    double weighted_alpha_norm = std::sqrt(weighted_alpha_norm_sq / total_weight);

    std::cout << "\n========================================" << std::endl;
    std::cout << "Phase-space averaged alpha components:" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "Number of valid points: " << n_valid_points << std::endl;
    std::cout << "Total weight (integrated intensity): " << total_weight << std::endl;
    std::cout << std::endl;
    std::cout << "  <alpha_x> = " << weighted_alpha_x << std::endl;
    std::cout << "  <alpha_y> = " << weighted_alpha_y << std::endl;
    std::cout << "  <alpha_z> = " << weighted_alpha_z << std::endl;
    std::cout << "  <|alpha|> = " << weighted_alpha_norm << std::endl;
    std::cout << std::endl;
    std::cout << "  <alpha_x> = " << (weighted_alpha_x * 1e3) << " × 10^-3" << std::endl;
    std::cout << "  <alpha_y> = " << (weighted_alpha_y * 1e3) << " × 10^-3" << std::endl;
    std::cout << "  <alpha_z> = " << (weighted_alpha_z * 1e3) << " × 10^-3" << std::endl;
    std::cout << "  <|alpha|> = " << (weighted_alpha_norm * 1e3) << " × 10^-3" << std::endl;

    // Berechne auch |<alpha>| (Magnitude des Vektors der Mittelwerte)
    double magnitude_of_mean = std::sqrt(weighted_alpha_x * weighted_alpha_x +
                                         weighted_alpha_y * weighted_alpha_y +
                                         weighted_alpha_z * weighted_alpha_z);
    std::cout << std::endl;
    std::cout << "  |<alpha>| = " << magnitude_of_mean << std::endl;
    std::cout << "  |<alpha>| = " << (magnitude_of_mean * 1e3) << " × 10^-3" << std::endl;

    // LaTeX Output
    std::cout << "\n========================================" << std::endl;
    std::cout << "LaTeX Output (for paper):" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "$\\overline{\\alpha}_x = " << std::fixed << std::setprecision(1) << std::showpos
              << (weighted_alpha_x * 1e3) << " \\times 10^{-3}$" << std::endl;
    std::cout << "$\\overline{\\alpha}_y = " << (weighted_alpha_y * 1e3) << " \\times 10^{-3}$" << std::endl;
    std::cout << "$\\overline{\\alpha}_z = " << (weighted_alpha_z * 1e3) << " \\times 10^{-3}$" << std::endl;
    std::cout << "$\\overline{|\\alpha|} = " << std::noshowpos << (weighted_alpha_norm * 1e3)
              << " \\times 10^{-3}$" << std::endl;

    // Optional: Speichere Ergebnisse in JSON
    json output;
    output["decay"] = "Lambda_c -> p K- pi+";
    output["n_points"] = n_valid_points;
    output["total_weight"] = total_weight;
    output["weighted_alpha_x"] = weighted_alpha_x;
    output["weighted_alpha_y"] = weighted_alpha_y;
    output["weighted_alpha_z"] = weighted_alpha_z;
    output["weighted_alpha_norm"] = weighted_alpha_norm;
    output["magnitude_of_mean_alpha"] = magnitude_of_mean;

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
