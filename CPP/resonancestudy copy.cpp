#include "EvtGenModels/EvtThreeBodyDecays.hh"
#include "ThreeBodyAmplitudeModel.hh"

#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <unistd.h> // Für getcwd
#include <cmath>
#include <filesystem> // Für Dateisystem-Operationen
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TArrow.h"
#include "TLatex.h"

namespace fs = std::filesystem;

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

struct Polarimetry
{
    std::string name;
    double wert1;
    double wert2;
};

int main(int argc, char const *argv[])
{
    // Parse command-line arguments
    bool savePlots = true;              // Default: speichere Plots
    std::string specificResonance = ""; // Wenn leer, verarbeite alle

    for (int i = 1; i < argc; ++i)
    {
        std::string arg(argv[i]);
        if (arg == "--no-plots" || arg == "-n")
        {
            savePlots = false;
            std::cout << "Plot-Speicherung deaktiviert (--no-plots)" << std::endl;
        }
        else if (arg == "--help" || arg == "-h")
        {
            std::cout << "Usage: " << argv[0] << " [OPTIONS] [RESONANCE]" << std::endl;
            std::cout << "\nOptionen:" << std::endl;
            std::cout << "  --no-plots, -n       : Deaktiviert das Speichern von Plots" << std::endl;
            std::cout << "  --help, -h           : Zeigt diese Hilfe an" << std::endl;
            std::cout << "\nResonanz-Filter:" << std::endl;
            std::cout << "  RESONANCE            : Name der zu verarbeitenden Resonanz (ohne .json)" << std::endl;
            std::cout << "                         Beispiele: L1405_only, K892_only, D1232_only" << std::endl;
            std::cout << "                         Wenn nicht angegeben, werden alle Resonanzen verarbeitet" << std::endl;
            std::cout << "\nBeispiele:" << std::endl;
            std::cout << "  " << argv[0] << "                    # Alle Resonanzen mit Plots" << std::endl;
            std::cout << "  " << argv[0] << " --no-plots        # Alle Resonanzen ohne Plots" << std::endl;
            std::cout << "  " << argv[0] << " K892_only         # Nur K*(892) mit Plots" << std::endl;
            std::cout << "  " << argv[0] << " --no-plots L1405_only  # Nur Λ(1405) ohne Plots" << std::endl;
            return 0;
        }
        else if (arg[0] != '-')
        {
            // Argument ohne führenden Bindestrich -> Resonanzname
            specificResonance = arg;
            // Füge .json hinzu, falls nicht vorhanden
            if (specificResonance.find(".json") == std::string::npos)
            {
                specificResonance += "_only";
            }
        }
    }

    std::string jsonFileFolderPath = "json/xic_resonances";

    // Erstelle Vektor mit allen JSON-Dateien aus dem Ordner
    std::vector<std::string> jsonFiles;

    if (!specificResonance.empty())
    {
        // Verarbeite nur die spezifische Resonanz
        std::string filePath = jsonFileFolderPath + "/" + specificResonance + ".json";
        if (fs::exists(filePath))
        {
            jsonFiles.push_back(filePath);
            std::cout << "Verarbeite spezifische Resonanz: " << specificResonance << std::endl;
        }
        else
        {
            std::cerr << "Fehler: Datei " << filePath << " existiert nicht!" << std::endl;
            std::cerr << "Verfügbare Resonanzen im Ordner " << jsonFileFolderPath << ":" << std::endl;
            for (const auto &entry : fs::directory_iterator(jsonFileFolderPath))
            {
                if (entry.is_regular_file() && entry.path().extension() == ".json")
                {
                    std::cerr << "  - " << entry.path().stem().string() << std::endl;
                }
            }
            return 1;
        }
    }
    else
    {
        // Verarbeite alle JSON-Dateien
        try
        {
            for (const auto &entry : fs::directory_iterator(jsonFileFolderPath))
            {
                if (entry.is_regular_file() && entry.path().extension() == ".json")
                {
                    jsonFiles.push_back(entry.path().string());
                    std::cout << "Gefundene Datei: " << entry.path().filename() << std::endl;
                }
            }
        }
        catch (const std::exception &e)
        {
            std::cerr << "Fehler beim Lesen des Ordners: " << e.what() << std::endl;
            return 1;
        }
    }

    if (jsonFiles.empty())
    {
        std::cerr << "Keine JSON-Dateien im Ordner " << jsonFileFolderPath << " gefunden!" << std::endl;
        return 1;
    }

    std::cout << "\nInsgesamt " << jsonFiles.size() << " JSON-Datei(en) gefunden." << std::endl;
    std::cout << "Starte Berechnungen...\n"
              << std::endl;

    std::vector<Polarimetry> values;

    // Schleife über alle gefundenen JSON-Dateien
    for (const auto &jsonFilePath : jsonFiles)
    {

        // Extrahiere den Dateinamen ohne Pfad und Extension für Ausgabedateien
        std::string fileName = fs::path(jsonFilePath).stem().string();
        std::cout << "\n========================================" << std::endl;
        std::cout << "Verarbeite: " << fileName << std::endl;
        std::cout << "========================================\n"
                  << std::endl;

        //      JSON-Datei laden
        std::ifstream file(jsonFilePath);
        if (!file)
        {
            // Zeige den aktuellen Arbeitsordner an, um Probleme mit dem Dateizugriff zu diagnostizieren
            char buf[256];
            std::cout << "Fehler beim Öffnen der Datei! Aktueller Pfad: "
                      << getcwd(buf, sizeof(buf)) << std::endl;
            EvtGenReport(EVTGEN_INFO, "EvtGen")
                << "Konnte die JSON-Datei nicht öffnen!" << std::endl;
        }

        json decayData;
        try
        {
            file >> decayData;
        }
        catch (const std::exception &e)
        {
            EvtGenReport(EVTGEN_ERROR, "EvtGen")
                << "Error parsing JSON file: " << e.what() << std::endl;
        }

        EvtThreeBodyDecays decayer;

        // std::cout << "Loaded JSON data: " << decayData.dump(1) << std::endl;

        auto model = decayer.createDecayModel(decayData, false);

        std::cout << "Decay model created successfully." << std::endl;

        nlohmann::json decDescription;
        std::cout << "Creating decay model from JSON data..." << std::endl;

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

        double s12_min = pow(mDaug1 + mDaug2, 2);
        double s12_max = pow(mParent - mDaug3, 2);

        double s23_min = pow(mDaug2 + mDaug3, 2);
        double s23_max = pow(mParent - mDaug1, 2);

        double s13_min = pow(mDaug1 + mDaug3, 2);
        double s13_max = pow(mParent - mDaug2, 2);

        int N1 = 100;
        int N2 = 100;

        // list for all dalitz points
        std::vector<MandelstamTuple> dalitzPoints;
        std::vector<Tensor4Dcomp> amplitudes;
        std::vector<double> intensities;
        // Loop over all Dalitz points in mParent rest frame

        TH2D *hDalitz = new TH2D("hDalitz", "Dalitz Plot; s_{12} [GeV^{2}]; s_{23} [GeV^{2}]", N1 + 1, s13_min, s13_max, N2 + 1, s23_min, s23_max);

        for (int i = 0; i <= N1; i++)
        {
            double s13 = s13_min + i * (s13_max - s13_min) / N1;

            double num = (mParent * mParent - mDaug2 * mDaug2 - s13) * (s13 - mDaug1 * mDaug1 + mDaug3 * mDaug3);
            double rad2 = lambda(mParent * mParent, s13, mDaug2 * mDaug2);
            double rad1 = lambda(s13, mDaug1 * mDaug1, mDaug3 * mDaug3);

            double s23_min_dyn = (mDaug2 * mDaug2 + mDaug3 * mDaug3 + (1.0 / (2.0 * s13)) * (num - sqrt(rad1 * rad2)));
            double s23_max_dyn = (mDaug2 * mDaug2 + mDaug3 * mDaug3 + (1.0 / (2.0 * s13)) * (num + sqrt(rad1 * rad2)));

            // Berechne Intensität und fülle Histogramm
            for (int j = 0; j <= N2; j++)
            {
                double s23 = s23_min_dyn + j * (s23_max_dyn - s23_min_dyn) / N2;
                double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

                MandelstamTuple mandelstam = {s13, s23, s12};

                MandelstamTuple mandelstam_calc = {s23, s13, s12};
                dalitzPoints.push_back(mandelstam);

                Tensor4Dcomp amplitude = model->amplitude4d(mandelstam_calc, 1);
                amplitudes.push_back(amplitude);

                double modelintensity = model->intensity(mandelstam_calc, 1);
                intensities.push_back(modelintensity);
            }
        }

        // Annahme: s1_min, s1_max, s2_min, s2_max sind die Dalitz-Limits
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

        for (int i = 1; i <= hDalitz2->GetNbinsX(); ++i)
        {
            for (int j = 1; j <= hDalitz2->GetNbinsY(); ++j)
            {
                double s23 = hDalitz2->GetXaxis()->GetBinCenter(i);
                double s13 = hDalitz2->GetYaxis()->GetBinCenter(j);
                MandelstamTuple sigma = invariants(mDaug1, mDaug2, mDaug3, mParent, s13, s23);
                double s12 = sigma[2];

                // Kibble-Check: Prüfe ob der Punkt physikalisch erlaubt ist
                // if (!isPhysical(s12, s23, s13, mDaug1, mDaug2, mDaug3, mParent)) {
                //    continue; // Überspringe nicht-physikalische Punkte
                //}

                MandelstamTuple sigma_calc = {s23, s13, s12};
                int reference_frame = 1;
                // std::cout << jsonFilePath << std::endl;
                //  if json file K -> reference_frame 1, for L reference_frame 2, for D reference_frame 3
                if (jsonFilePath.find('D') != std::string::npos)
                {
                    reference_frame = 3;
                    // std::cout << "l" << std::endl;
                }
                if (jsonFilePath.find('L') != std::string::npos)
                {
                    reference_frame = 2;
                    // std::cout << jsonFilePath << std::endl;
                }

                double intensity = model->intensity(sigma_calc, reference_frame);
                if (intensity > 0 and intensity != std::nan(""))
                {
                    hDalitz2->SetBinContent(i, j, intensity);

                    // Use reference_subsystem = 1 like in Python notebook (cell 14)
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

        // plot Dalitz with points from list

        for (size_t idx = 0; idx < dalitzPoints.size(); ++idx)
        {
            double s13 = dalitzPoints[idx][0];
            double s23 = dalitzPoints[idx][1];
            double intensity = intensities[idx];
            int binX = hDalitz->GetXaxis()->FindBin(s13);
            int binY = hDalitz->GetYaxis()->FindBin(s23);
            hDalitz->SetBinContent(binX, binY, intensity);
        }

        bool cut_Kstar = false;

        // cut out m^2(Kpi) around K* mass
        double mKstarsq = 0.892 * 0.892;                  // GeV^2
        double mKstar = 0.892;                            // GeV
        double width = 0.020;                             // GeV
        double width_sq = width * (2.0 * mKstar + width); // GeV^2
        if (cut_Kstar)
        {
            for (int i = 1; i <= hDalitz2->GetNbinsX(); ++i)
            {
                for (int j = 1; j <= hDalitz2->GetNbinsY(); ++j)
                {
                    double s23 = hDalitz2->GetXaxis()->GetBinCenter(i);
                    if (std::abs(s23 - mKstarsq) > width_sq)
                    {
                        hDalitz2->SetBinContent(i, j, 0.0);
                        hAlphaX->SetBinContent(i, j, 0.0);
                        hAlphaY->SetBinContent(i, j, 0.0);
                        hAlphaZ->SetBinContent(i, j, 0.0);
                        hAlphaAbs->SetBinContent(i, j, 0.0);
                        hItimesAlphaX->SetBinContent(i, j, 0.0);
                        hItimesAlphaY->SetBinContent(i, j, 0.0);
                        hItimesAlphaZ->SetBinContent(i, j, 0.0);
                    }
                }
            }
        }

        // Calculate phase-space averaged alpha values first (needed for vector field plot)
        double weighted_ax = 0.0;
        double weighted_ay = 0.0;
        double weighted_az = 0.0;
        double weighted_alpha_sq = 0.0;
        double total_weight = 0.0;
        int count_nonzero = 0;

        for (int i = 1; i <= hDalitz2->GetNbinsX(); ++i)
        {
            for (int j = 1; j <= hDalitz2->GetNbinsY(); ++j)
            {
                double ax = hAlphaX->GetBinContent(i, j);
                double ay = hAlphaY->GetBinContent(i, j);
                double az = hAlphaZ->GetBinContent(i, j);
                double intensity = hDalitz2->GetBinContent(i, j);

                if (!std::isnan(ax) && !std::isnan(ay) && !std::isnan(az) &&
                    !std::isnan(intensity) && intensity > 0)
                {
                    double alpha_norm_sq = ax * ax + ay * ay + az * az;
                    weighted_ax += ax * intensity;
                    weighted_ay += ay * intensity;
                    weighted_az += az * intensity;
                    weighted_alpha_sq += alpha_norm_sq * intensity;
                    total_weight += intensity;
                    count_nonzero += 1;
                }
            }
        }

        double avg_alpha_norm = 0.0;
        if (total_weight > 0)
        {
            avg_alpha_norm = std::sqrt(weighted_alpha_sq / total_weight);
        }

        // --- Total Polarimetry Vector Field (Quiver-Plot ohne Hintergrund) ---
        TCanvas *cVec = new TCanvas("cVec", "Total Polarimetry Vector Field", 900, 800);
        cVec->SetRightMargin(0.12);

        // Erstelle einen leeren Frame mit den richtigen Achsengrenzen (kein Hintergrund)
        TH2D *hFrame = new TH2D("hFrame", "; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                nx, s23_min - 0.05, s23_max + 0.05, ny, s13_min - 0.05, s13_max + 0.05);
        hFrame->SetStats(0);
        hFrame->Draw();

        // Pfeile nur auf grobem Raster, damit es übersichtlich bleibt
        int stride = 6; // alle 6 Bins ein Pfeil
        // Finde den maximalen |α|-Wert für Normierung
        double max_alpha_abs = hAlphaAbs->GetMaximum();
        double base_arrow_length = 0.1 * (hAlphaAbs->GetXaxis()->GetXmax() - hAlphaAbs->GetXaxis()->GetXmin()) / hAlphaAbs->GetNbinsX();

        for (int i = 1; i <= hAlphaAbs->GetNbinsX(); i += stride)
        {
            for (int j = 1; j <= hAlphaAbs->GetNbinsY(); j += stride)
            {
                double s13 = hAlphaAbs->GetXaxis()->GetBinCenter(i);
                double s23 = hAlphaAbs->GetYaxis()->GetBinCenter(j);
                double ax = hAlphaX->GetBinContent(i, j);
                double az = hAlphaZ->GetBinContent(i, j);
                double alpha_abs = hAlphaAbs->GetBinContent(i, j);

                if (alpha_abs > 1e-3)
                {
                    // Pfeil-Länge proportional zu |α|
                    double scale = 50.0;
                    double arrow_length = base_arrow_length * scale * (alpha_abs / max_alpha_abs);
                    double dx = arrow_length * az / alpha_abs; // z-component as X-direction
                    double dy = arrow_length * ax / alpha_abs; // x-component as Y-direction

                    TArrow *arrow_K = new TArrow(s13, s23, s13 + dx, s23 + dy, 0.005, "|>");
                    arrow_K->SetLineColor(kBlack);
                    arrow_K->SetLineWidth(1 + (int)(3 * alpha_abs / max_alpha_abs));
                    arrow_K->Draw();
                }
            }
        }

        // Füge Text mit avg_alpha_norm hinzu
        TLatex *text = new TLatex();
        text->SetNDC();
        text->SetTextSize(0.04);
        text->SetTextFont(42);
        char avg_text[100];
        sprintf(avg_text, "#bar{|#alpha|} = %.3f", avg_alpha_norm);
        text->DrawLatex(0.7, 0.85, avg_text);

        if (savePlots)
        {
            // Erstelle Ausgabeordner für diese Resonanz
            std::string outputDir = "Plots/Xic/" + fileName;
            fs::create_directories(outputDir);

            cVec->SaveAs((outputDir + "/polarimetry_vectorfield.png").c_str());
            std::cout << "  → Gespeichert: " << outputDir << "/polarimetry_vectorfield.png" << std::endl;
        }
        delete text;
        delete hFrame;
        delete cVec;

        // Canvas für Dalitz und Polarimetrie
        TCanvas *c1 = new TCanvas("c1", "Dalitz Plot", 800, 600);
        c1->cd(1);
        hDalitz2->Draw("COLZ");

        if (savePlots)
        {
            std::string outputDir = "Plots/Xic/" + fileName;
            c1->SaveAs((outputDir + "/dalitz_plot.png").c_str());
            std::cout << "  → Gespeichert: " << outputDir << "/dalitz_plot.png" << std::endl;
        }
        delete c1;
        delete hDalitz;

        // Canvas für Polarimetrie-Komponenten mit einheitlicher Skala
        // Finde globales Min/Max für Alpha-Komponenten
        double alpha_min = std::min({hAlphaX->GetMinimum(), hAlphaY->GetMinimum(), hAlphaZ->GetMinimum()});
        double alpha_max = std::max({hAlphaX->GetMaximum(), hAlphaY->GetMaximum(), hAlphaZ->GetMaximum()});
        double alpha_range = std::max(std::abs(alpha_min), std::abs(alpha_max));

        TCanvas *cAlpha = new TCanvas("cAlpha", "Polarimetry Vector Field", 1200, 600);
        cAlpha->Divide(3, 1);
        cAlpha->cd(1);
        hAlphaX->GetZaxis()->SetRangeUser(-alpha_range, alpha_range);
        hAlphaX->Draw("COLZ");
        cAlpha->cd(2);
        hAlphaY->GetZaxis()->SetRangeUser(-alpha_range, alpha_range);
        hAlphaY->Draw("COLZ");
        cAlpha->cd(3);
        hAlphaZ->GetZaxis()->SetRangeUser(-alpha_range, alpha_range);
        hAlphaZ->Draw("COLZ");
        if (savePlots)
        {
            std::string outputDir = "Plots/Xic/" + fileName;
            cAlpha->SaveAs((outputDir + "/polarimetry_components.png").c_str());
            std::cout << "  → Gespeichert: " << outputDir << "/polarimetry_components.png" << std::endl;
        }
        delete cAlpha;

        // Canvas für I * Alpha mit einheitlicher Skala
        // Finde globales Min/Max für I*Alpha-Komponenten
        double Ialpha_min = std::min({hItimesAlphaX->GetMinimum(), hItimesAlphaY->GetMinimum(), hItimesAlphaZ->GetMinimum()});
        double Ialpha_max = std::max({hItimesAlphaX->GetMaximum(), hItimesAlphaY->GetMaximum(), hItimesAlphaZ->GetMaximum()});
        double Ialpha_range = std::max(std::abs(Ialpha_min), std::abs(Ialpha_max));

        TCanvas *cIalpha = new TCanvas("cIalpha", "I * Alpha", 1200, 600);
        cIalpha->Divide(3, 1);
        cIalpha->cd(1);
        hItimesAlphaX->GetZaxis()->SetRangeUser(-Ialpha_range, Ialpha_range);
        hItimesAlphaX->Draw("COLZ");
        cIalpha->cd(2);
        hItimesAlphaY->GetZaxis()->SetRangeUser(-Ialpha_range, Ialpha_range);
        hItimesAlphaY->Draw("COLZ");
        cIalpha->cd(3);
        hItimesAlphaZ->GetZaxis()->SetRangeUser(-Ialpha_range, Ialpha_range);
        hItimesAlphaZ->Draw("COLZ");
        if (savePlots)
        {
            std::string outputDir = "Plots/Xic/" + fileName;
            cIalpha->SaveAs((outputDir + "/polarimetry_Ialpha.png").c_str());
            std::cout << "  → Gespeichert: " << outputDir << "/polarimetry_Ialpha.png" << std::endl;
        }

        // Canvas für Betrag
        TCanvas *cAbs = new TCanvas("cAbs", "|Alpha|", 800, 600);
        hAlphaAbs->Draw("COLZ");
        hAlphaAbs->SetTitle("Polarimetry Magnitude |#alpha| #Xi_{c}");
        if (savePlots)
        {
            std::string outputDir = "Plots/Xic/" + fileName;
            cAbs->SaveAs((outputDir + "/polarimetry_abs.png").c_str());
            std::cout << "  → Gespeichert: " << outputDir << "/polarimetry_abs.png" << std::endl;
        }

        // Normalize by total intensity (already calculated above)
        if (total_weight > 0)
        {
            double avg_ax = weighted_ax / total_weight;
            double avg_ay = weighted_ay / total_weight;
            double avg_az = weighted_az / total_weight;
            double avg_alpha_norm = std::sqrt(weighted_alpha_sq / total_weight); // overline(|alpha|)

            // Calculate |alpha_bar| from components: sqrt(avg_ax^2 + avg_ay^2 + avg_az^2)
            double magnitude_from_components = std::sqrt(avg_ax * avg_ax + avg_ay * avg_ay + avg_az * avg_az);

            // Calculate polar coordinates
            double theta = std::acos(avg_az / magnitude_from_components);
            double phi = M_PI - std::atan2(avg_ay, -avg_ax);

            std::cout << "\n========== Phase-Space Averaged Polarimetry (" << fileName << ") ==========" << std::endl;
            std::cout << "Weighted average alpha_x: " << avg_ax << " = " << (avg_ax * 1e3) << " × 10^-3" << std::endl;
            std::cout << "Weighted average alpha_y: " << avg_ay << " = " << (avg_ay * 1e3) << " × 10^-3" << std::endl;
            std::cout << "Weighted average alpha_z: " << avg_az << " = " << (avg_az * 1e3) << " × 10^-3" << std::endl;
            std::cout << "\nAveraged magnitude overline(|alpha|): " << avg_alpha_norm
                      << " = " << (avg_alpha_norm * 1e3) << " × 10^-3" << std::endl;
            std::cout << "  (calculated as sqrt(<|alpha|^2>))" << std::endl;
            std::cout << "\n|alpha_bar| from components: " << magnitude_from_components
                      << " = " << (magnitude_from_components * 1e3) << " × 10^-3" << std::endl;
            std::cout << "  (calculated as sqrt(alpha_bar_x^2 + alpha_bar_y^2 + alpha_bar_z^2))" << std::endl;
            std::cout << "\nPolar coordinates:" << std::endl;
            std::cout << "  theta = " << theta << " rad = " << (theta / M_PI) << " π = "
                      << (theta * 180.0 / M_PI) << "°" << std::endl;
            std::cout << "  phi = " << phi << " rad = " << (phi / M_PI) << " π = "
                      << (phi * 180.0 / M_PI) << "°" << std::endl;
            std::cout << "\nTotal intensity (phase space): " << total_weight << std::endl;
            std::cout << "Number of non-zero bins: " << count_nonzero << std::endl;
            std::cout << "======================================================" << std::endl;
            values.push_back({fileName, avg_az, avg_alpha_norm});
        }
        else
        {
            std::cout << "Warning: No valid intensity found in phase space!" << std::endl;
        }

        delete cAbs;

        // Speicher freigeben
        delete hAlphaX;
        delete hAlphaY;
        delete hAlphaZ;
        delete hAlphaAbs;
        delete hItimesAlphaX;
        delete hItimesAlphaY;
        delete hItimesAlphaZ;
        delete hDalitz2;
        delete cIalpha;

        std::cout << "\n✓ Resonanz " << fileName << " erfolgreich verarbeitet!\n"
                  << std::endl;

    } // Ende der for-Schleife über alle JSON-Dateien

    std::cout << "\n========================================" << std::endl;
    if (jsonFiles.size() == 1)
    {
        std::cout << "Resonanz erfolgreich verarbeitet!" << std::endl;
    }
    else
    {
        std::cout << "Alle " << jsonFiles.size() << " Resonanzen erfolgreich verarbeitet!" << std::endl;
    }
    std::cout << "========================================\n"
              << std::endl;

    for (const auto &e : values)
    {
        std::cout << e.name << ": " << e.wert1 << ", " << e.wert2 << std::endl;
    }

    return 0;
}
