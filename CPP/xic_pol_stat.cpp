#include "EvtGenModels/EvtThreeBodyDecays.hh"
#include "ThreeBodyAmplitudeModel.hh"

#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <unistd.h> // Für getcwd
#include <cmath>
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TArrow.h"
#include <chrono>
#include <iomanip>

// Berechnet die drei Mandelstam-Invarianten aus zwei gegebenen und den Massen (analog zu Julia)
// Falls eine der drei Invarianten < 0 ist, wird sie aus den anderen beiden und sum(ms^2) berechnet
// ms = {m1, m2, m3, m0}
// Rückgabe: std::tuple<s12, s23, s13>
inline MandelstamTuple invariants(
    double m1, double m2, double m3, double m0,
    double s12 = -1.0, double s23 = -1.0, double s13 = -1.0)
{
    double sumsq = m1 * m1 + m2 * m2 + m3 * m3 + m0 * m0;
    int n_missing = (s12 < 0) + (s23 < 0) + (s13 < 0);
    if (n_missing != 1)
    {
        throw std::invalid_argument("Exactly two invariants must be given (the third < 0)");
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

// Prüft, ob ein Satz Mandelstam-Variablen physikalisch ist (analog zu Julia/phase_space.jl)
inline bool isPhysical(double s12, double s23, double s13, double m1, double m2, double m3, double m0)
{
    // Kibble-Funktion
    auto lambda = [](double x, double y, double z)
    {
        return x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z;
    };
    double M2 = m0 * m0;
    double l1 = lambda(M2, m1 * m1, s12);
    double l2 = lambda(M2, m2 * m2, s23);
    double l3 = lambda(M2, m3 * m3, s13);
    double kibble = lambda(l1, l2, l3);
    // Kinematische Grenzen
    double s12_min = pow(m1 + m2, 2);
    double s12_max = pow(m0 - m3, 2);
    double s23_min = pow(m2 + m3, 2);
    double s23_max = pow(m0 - m1, 2);
    double s13_min = pow(m1 + m3, 2);
    double s13_max = pow(m0 - m2, 2);
    bool inrange = (s12 > s12_min) && (s12 < s12_max) && (s23 > s23_min) && (s23 < s23_max) && (s13 > s13_min) && (s13 < s13_max);
    return (kibble < 0.0) && inrange;
}

inline double lambda(double x, double y, double z)
{
    return x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z;
}

int helicity_to_index(double h)
{
    // Python mapping: negative helicity -> index 1, positive -> index 0
    if (h == -0.5)
        return 1; // Negative helicity -> Index 1
    if (h == +0.5)
        return 0; // Positive helicity -> Index 0
    // Optional: Fehlerbehandlung
    return -1;
}
// Pauli-Matrizen
const std::complex<double> pauli[3][2][2] = {
    {{0, 1}, {1, 0}},
    {{0, std::complex<double>(0, -1)}, // sigma_y
     {std::complex<double>(0, 1), 0}},
    {{1, 0}, {0, -1}}};

// Werte für Spin-1/2
const double helicities[2] = {-0.5, +0.5};

// Annahme: aligned_amplitude(l0, l1, l2, l3, ...) ist implementiert

std::array<double, 3> compute_polarimetry(
    MandelstamTuple mandelstam,
    ThreeBodyAmplitudeModel *model,
    int reference_subsystem = 1,
    const std::vector<int> &ref = {-1, -1, -1, -1})
{
    std::complex<double> numerator[3] = {0, 0, 0};
    double denominator = 0.0;

    for (int l0 = 0; l0 < 2; ++l0)
    {
        for (int l0p = 0; l0p < 2; ++l0p)
        {
            for (int l1 = 0; l1 < 2; ++l1)
            {
                // Use reference_subsystem like in Python
                std::vector<int> hels_A = {helicity_to_index(helicities[l1]), 0, 0, helicity_to_index(helicities[l0])};
                std::vector<int> hels_Ap = {helicity_to_index(helicities[l1]), 0, 0, helicity_to_index(helicities[l0p])};
                auto A = model->amplitude(mandelstam, hels_A, reference_subsystem);
                auto Ap = model->amplitude(mandelstam, hels_Ap, reference_subsystem);
                // Correct index mapping: l0/l0p are now correctly mapped via helicity_to_index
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
    // Process 100 statistical bootstrap samples (stat_0 to stat_99)
    std::vector<std::string> stat_samples;
    for (int i = 20; i < 101; ++i)
    {
        stat_samples.push_back("model_sample_" + std::to_string(i));
    }

    auto start_time = std::chrono::steady_clock::now();
    int total_samples = stat_samples.size();
    int processed_samples = 0;

    std::cout << "\n========================================" << std::endl;
    std::cout << "Processing " << total_samples << " statistical samples..." << std::endl;
    std::cout << "========================================\n"
              << std::endl;

    for (const auto &samplename : stat_samples)
    {
        std::string jsonFilePath = "/home/hvdsmagt/Julia/polarimetry/CPP/json/stat_json/" + samplename + ".json";
        std::cout << "Processing file: " << jsonFilePath << std::endl;

        // JSON-Datei laden
        std::ifstream file(jsonFilePath);

        if (!file)
        {
            std::cerr << "Error: Could not open file " << jsonFilePath << std::endl;
            continue;
        }

        json decayData;
        try
        {
            file >> decayData;
        }
        catch (const std::exception &e)
        {
            std::cerr << "Error parsing JSON file: " << e.what() << std::endl;
            continue;
        }

        EvtThreeBodyDecays decayer;
        auto model = decayer.createDecayModel(decayData, false);

        std::cout << "Decay model created successfully." << std::endl;

        nlohmann::json decDescription;

        // Überprüfe, ob die Zerfallsbeschreibung vorhanden ist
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
        double mDaug1 = final_state[0]["mass"];
        double mDaug2 = final_state[1]["mass"];
        double mDaug3 = final_state[2]["mass"];

        std::cout << "Loaded masses: mParent = " << mParent
                  << ", mDaug1 = " << mDaug1
                  << ", mDaug2 = " << mDaug2
                  << ", mDaug3 = " << mDaug3 << std::endl;

        double s23_min = pow(mDaug2 + mDaug3, 2);
        double s23_max = pow(mParent - mDaug1, 2);
        double s13_min = pow(mDaug1 + mDaug3, 2);
        double s13_max = pow(mParent - mDaug2, 2);

        // 200x200 grid like requested
        int nx = 200;
        int ny = 200;

        // Polarimetrie-Histogramme für jede Komponente und Betrag
        TH2D *hDalitz2 = new TH2D("dalitz2", "Dalitz Plot; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                  nx, s23_min, s23_max, ny, s13_min, s13_max);
        TH2D *hAlphaX = new TH2D("hAlphaX", "#Xi_{c}, #alpha_{x}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                 nx, s23_min, s23_max, ny, s13_min, s13_max);
        TH2D *hAlphaY = new TH2D("hAlphaY", "#Xi_{c}, #alpha_{y}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                 nx, s23_min, s23_max, ny, s13_min, s13_max);
        TH2D *hAlphaZ = new TH2D("hAlphaZ", "#Xi_{c}, #alpha_{z}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                 nx, s23_min, s23_max, ny, s13_min, s13_max);
        TH2D *hAlphaAbs = new TH2D("hAlphaAbs", "#Xi_{c}, |#alpha|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, s23_min, s23_max, ny, s13_min, s13_max);
        TH2D *hItimesAlphaX = new TH2D("hItimesAlphaX", "#Xi_{c}, I * #alpha_{x}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                       nx, s23_min, s23_max, ny, s13_min, s13_max);
        TH2D *hItimesAlphaY = new TH2D("hItimesAlphaY", "#Xi_{c}, I * #alpha_{y}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                       nx, s23_min, s23_max, ny, s13_min, s13_max);
        TH2D *hItimesAlphaZ = new TH2D("hItimesAlphaZ", "#Xi_{c}, I * #alpha_{z}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                       nx, s23_min, s23_max, ny, s13_min, s13_max);

        // Fixed grid with Kibble check
        std::cout << "Calculating polarimetry on " << nx << " x " << ny << " grid..." << std::endl;
        int valid_points = 0;
        int total_grid_points = nx * ny;

        for (int i = 1; i <= hDalitz2->GetNbinsX(); ++i)
        {
            for (int j = 1; j <= hDalitz2->GetNbinsY(); ++j)
            {
                double s23 = hDalitz2->GetXaxis()->GetBinCenter(i);
                double s13 = hDalitz2->GetYaxis()->GetBinCenter(j);
                double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

                // Kibble check (like in xic_component_intensities.cpp)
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

                valid_points++;

                MandelstamTuple sigma_calc = {s23, s13, s12};
                int reference_frame = 1; // pK in rest frame of parent along z-axis

                double intensity = model->intensity(sigma_calc, reference_frame);
                if (intensity > 0 && !std::isnan(intensity))
                {
                    hDalitz2->SetBinContent(i, j, intensity);

                    // Use reference_subsystem = 1 like in Python notebook
                    auto alpha = compute_polarimetry(sigma_calc, model.get(), reference_frame);

                    if (!std::isnan(alpha[0]) && !std::isnan(alpha[1]) && !std::isnan(alpha[2]))
                    {
                        hAlphaX->SetBinContent(i, j, alpha[0]);
                        hAlphaY->SetBinContent(i, j, alpha[1]);
                        hAlphaZ->SetBinContent(i, j, alpha[2]);

                        hItimesAlphaX->SetBinContent(i, j, intensity * alpha[0]);
                        hItimesAlphaY->SetBinContent(i, j, intensity * alpha[1]);
                        hItimesAlphaZ->SetBinContent(i, j, intensity * alpha[2]);
                        double abs_alpha = std::sqrt(alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2]);
                        hAlphaAbs->SetBinContent(i, j, abs_alpha);
                    }
                }
            }
        }

        std::cout << "Grid calculation complete: " << valid_points << " / " << total_grid_points
                  << " valid points (" << (100.0 * valid_points / total_grid_points) << "%)" << std::endl;

        // Save ROOT file
        std::string rootfilename = "Root_stat/" + samplename + "_polarimetry_histograms.root";
        TFile *outFile = new TFile(rootfilename.c_str(), "RECREATE");
        hAlphaX->Write();
        hAlphaY->Write();
        hAlphaZ->Write();
        hAlphaAbs->Write();
        hItimesAlphaX->Write();
        hItimesAlphaY->Write();
        hItimesAlphaZ->Write();
        hDalitz2->Write();
        outFile->Close();

        std::cout << "Saved ROOT file: " << rootfilename << std::endl;

        delete outFile;

        // Speicher freigeben
        delete hAlphaX;
        delete hAlphaY;
        delete hAlphaZ;
        delete hAlphaAbs;
        delete hItimesAlphaX;
        delete hItimesAlphaY;
        delete hItimesAlphaZ;
        delete hDalitz2;

        // Zeit-Schätzung
        processed_samples++;
        auto current_time = std::chrono::steady_clock::now();
        auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(current_time - start_time);

        double avg_time_per_sample = elapsed.count() / static_cast<double>(processed_samples);
        int remaining_samples = total_samples - processed_samples;
        double estimated_remaining_seconds = avg_time_per_sample * remaining_samples;

        int hours = static_cast<int>(estimated_remaining_seconds / 3600);
        int minutes = static_cast<int>((estimated_remaining_seconds - hours * 3600) / 60);
        int seconds = static_cast<int>(estimated_remaining_seconds - hours * 3600 - minutes * 60);

        std::cout << "\n--- Progress: " << processed_samples << "/" << total_samples
                  << " (" << std::fixed << std::setprecision(1)
                  << (100.0 * processed_samples / total_samples) << "%) ---" << std::endl;
        std::cout << "Elapsed time: " << (elapsed.count() / 60) << " min "
                  << (elapsed.count() % 60) << " s" << std::endl;
        std::cout << "Avg time per sample: " << std::fixed << std::setprecision(1)
                  << avg_time_per_sample << " s" << std::endl;

        if (remaining_samples > 0)
        {
            std::cout << "Estimated remaining time: ";
            if (hours > 0)
                std::cout << hours << " h ";
            if (minutes > 0 || hours > 0)
                std::cout << minutes << " min ";
            std::cout << seconds << " s" << std::endl;
        }
        std::cout << std::endl;
    }

    auto end_time = std::chrono::steady_clock::now();
    auto total_elapsed = std::chrono::duration_cast<std::chrono::seconds>(end_time - start_time);

    std::cout << "\n========================================" << std::endl;
    std::cout << "All statistical samples processed!" << std::endl;
    std::cout << "Total time: " << (total_elapsed.count() / 60) << " min "
              << (total_elapsed.count() % 60) << " s" << std::endl;
    std::cout << "========================================" << std::endl;

    return 0;
}
