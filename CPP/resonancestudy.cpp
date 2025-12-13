#include "EvtGenModels/EvtThreeBodyDecays.hh"
#include "ThreeBodyAmplitudeModel.hh"

#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <filesystem>
#include <algorithm>
#include <cmath>
#include <unistd.h>   // Für getcwd
#include <filesystem> // Für Dateisystem-Operationen
#include <set>        // Für std::set
#include <map>        // Für std::map
#include <algorithm>  // Für std::replace
#include <iomanip>    // Für std::setprecision
#include <chrono>     // Für Zeitabschätzung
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
    double avg_ax;
    double avg_ay;
    double avg_az;
    double avg_alpha_norm;
    double magnitude_from_components;
    double theta;
    double phi;
    double total_intensity;
};

int main(int argc, char const *argv[])
{
    // Parse command-line arguments
    bool savePlots = true;              // Default: speichere Plots
    bool saveJson = true;               // Default: speichere JSON
    bool processModels = true;          // Default: verarbeite alternative Modelle
    bool processStat = true;            // Default: verarbeite Bootstrap-Samples
    bool dokibble = false;              // Default: Kibble-Check deaktiviert
    std::string specificResonance = ""; // Wenn leer, verarbeite alle

    for (int i = 1; i < argc; ++i)
    {
        std::string arg(argv[i]);
        if (arg == "--no-plots" || arg == "-n")
        {
            savePlots = false;
            std::cout << "Plot-Speicherung deaktiviert (--no-plots)" << std::endl;
        }
        else if (arg == "--skip-json" || arg == "-J")
        {
            saveJson = false;
            std::cout << "JSON-Speicherung deaktiviert (--skip-json)" << std::endl;
        }
        else if (arg == "--skip-models" || arg == "-M")
        {
            processModels = false;
            std::cout << "Alternative Modelle werden übersprungen (--skip-models)" << std::endl;
        }
        else if (arg == "--skip-stat" || arg == "-S")
        {
            processStat = false;
            std::cout << "Bootstrap-Samples werden übersprungen (--skip-stat)" << std::endl;
        }
        else if (arg == "--default-only" || arg == "-D")
        {
            processModels = false;
            processStat = false;
            std::cout << "Nur Default-Modell wird verarbeitet (--default-only)" << std::endl;
        }
        else if (arg == "--help" || arg == "-h")
        {
            std::cout << "Usage: " << argv[0] << " [OPTIONS] [RESONANCE]" << std::endl;
            std::cout << "\nOptionen:" << std::endl;
            std::cout << "  --no-plots, -n       : Deaktiviert das Speichern von Plots" << std::endl;
            std::cout << "  --skip-json, -J      : Speichert keine JSON-Datei" << std::endl;
            std::cout << "  --skip-models, -M    : Überspringt alternative Modelle" << std::endl;
            std::cout << "  --skip-stat, -S      : Überspringt Bootstrap-Samples" << std::endl;
            std::cout << "  --default-only, -D   : Nur Default-Modell (kombiniert -M und -S)" << std::endl;
            std::cout << "  --help, -h           : Zeigt diese Hilfe an" << std::endl;
            std::cout << "\nResonanz-Filter:" << std::endl;
            std::cout << "  RESONANCE            : Name der zu verarbeitenden Resonanz" << std::endl;
            std::cout << "                         Beispiele: L(1405), K(892), D(1232)" << std::endl;
            std::cout << "                         Wenn nicht angegeben, werden alle Resonanzen verarbeitet" << std::endl;
            std::cout << "\nBeispiele:" << std::endl;
            std::cout << "  " << argv[0] << "                    # Alle Resonanzen mit Plots und JSON" << std::endl;
            std::cout << "  " << argv[0] << " -n                # Alle Resonanzen ohne Plots" << std::endl;
            std::cout << "  " << argv[0] << " -D \"K(892)\"       # Nur K*(892), nur Default-Modell" << std::endl;
            std::cout << "  " << argv[0] << " -n -J \"L(1405)\"   # Nur Λ(1405), keine Plots, kein JSON" << std::endl;
            std::cout << "  " << argv[0] << " -M -S             # Alle Resonanzen, aber nur Default-Modell" << std::endl;
            return 0;
        }
        else if (arg[0] != '-')
        {
            // Argument ohne führenden Bindestrich -> Resonanzname
            specificResonance = arg;
        }
    }

    // Lade das vollständige JSON-File mit allen Resonanzen
    std::string jsonFilePath = "json/default_model.json";

    std::cout << "Lade vollständige Decay-Beschreibung von: " << jsonFilePath << std::endl;

    std::ifstream file(jsonFilePath);
    if (!file)
    {
        char buf[256];
        std::cerr << "Fehler beim Öffnen der Datei! Aktueller Pfad: "
                  << getcwd(buf, sizeof(buf)) << std::endl;
        std::cerr << "Konnte die JSON-Datei nicht öffnen!" << std::endl;
        return 1;
    }

    json fullDecayData;
    try
    {
        file >> fullDecayData;
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error parsing JSON file: " << e.what() << std::endl;
        return 1;
    }

    // Extrahiere die decay_description
    nlohmann::json decDescription;
    for (const auto &dist : fullDecayData["distributions"])
    {
        if (dist["name"] == "default_model")
        {
            decDescription = dist["decay_description"];
            break;
        }
    }

    if (decDescription.empty())
    {
        std::cerr << "Keine decay_description gefunden!" << std::endl;
        return 1;
    }

    // Extrahiere alle chain-Namen (Resonanzen) aus der decay_description
    std::vector<std::string> resonanceNames;
    std::set<std::string> uniqueNames; // Zum Filtern von Duplikaten

    for (const auto &chain : decDescription["chains"])
    {
        std::string name = chain["name"];
        if (uniqueNames.insert(name).second)
        {
            resonanceNames.push_back(name);
        }
    }

    std::cout << "\nGefundene Resonanzen im vollständigen Modell: " << resonanceNames.size() << std::endl;
    for (const auto &name : resonanceNames)
    {
        std::cout << "  - " << name << std::endl;
    }

    // Filter nach spezifischer Resonanz, falls angegeben
    std::vector<std::string> resonancesToProcess;
    if (!specificResonance.empty())
    {
        auto it = std::find(resonanceNames.begin(), resonanceNames.end(), specificResonance);
        if (it != resonanceNames.end())
        {
            resonancesToProcess.push_back(specificResonance);
            std::cout << "\nVerarbeite nur spezifische Resonanz: " << specificResonance << std::endl;
        }
        else
        {
            std::cerr << "\nFehler: Resonanz '" << specificResonance << "' nicht gefunden!" << std::endl;
            std::cerr << "Verfügbare Resonanzen:" << std::endl;
            for (const auto &name : resonanceNames)
            {
                std::cerr << "  - " << name << std::endl;
            }
            return 1;
        }
    }
    else
    {
        resonancesToProcess = resonanceNames;
    }

    std::cout << "\nInsgesamt " << resonancesToProcess.size() << " Resonanz(en) zu verarbeiten." << std::endl;
    std::cout << "Starte Berechnungen...\n"
              << std::endl;

    std::vector<Polarimetry> values;

    // Schleife über alle zu verarbeitenden Resonanzen
    auto overall_start_time = std::chrono::steady_clock::now();
    int resonance_counter = 0;

    for (const auto &resonanceName : resonancesToProcess)
    {
        resonance_counter++;
        auto resonance_start_time = std::chrono::steady_clock::now();

        std::string fileName = resonanceName;
        // Ersetze Klammern und Sonderzeichen für Dateinamen
        std::replace(fileName.begin(), fileName.end(), '(', '_');
        std::replace(fileName.begin(), fileName.end(), ')', '_');
        std::replace(fileName.begin(), fileName.end(), '*', 's');

        std::cout << "\n========================================" << std::endl;
        std::cout << "[" << resonance_counter << "/" << resonancesToProcess.size() << "] Verarbeite: " << resonanceName << std::endl;

        // Zeitabschätzung
        if (resonance_counter > 1)
        {
            auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(
                               resonance_start_time - overall_start_time)
                               .count();
            double avg_time_per_resonance = elapsed / double(resonance_counter - 1);
            int remaining_resonances = resonancesToProcess.size() - resonance_counter + 1;
            int estimated_remaining_seconds = int(avg_time_per_resonance * remaining_resonances);

            int hours = estimated_remaining_seconds / 3600;
            int minutes = (estimated_remaining_seconds % 3600) / 60;
            int seconds = estimated_remaining_seconds % 60;

            std::cout << "Geschätzte verbleibende Zeit: ";
            if (hours > 0)
                std::cout << hours << "h ";
            if (minutes > 0 || hours > 0)
                std::cout << minutes << "m ";
            std::cout << seconds << "s" << std::endl;
        }
        std::cout << "========================================\n"
                  << std::endl;

        // Erstelle eine gefilterte decay_description nur für diese Resonanz
        nlohmann::json filteredDecDescription = decDescription;
        nlohmann::json filteredChains = nlohmann::json::array();

        for (const auto &chain : decDescription["chains"])
        {
            if (chain["name"] == resonanceName)
            {
                filteredChains.push_back(chain);
            }
        }

        filteredDecDescription["chains"] = filteredChains;

        std::cout << "Gefilterte chains für " << resonanceName << ": " << filteredChains.size() << " chain(s)" << std::endl;

        // Erstelle das vollständige JSON-Objekt für den Decayer
        nlohmann::json resonanceDecayData = fullDecayData;
        for (auto &dist : resonanceDecayData["distributions"])
        {
            if (dist["name"] == "default_model")
            {
                dist["decay_description"] = filteredDecDescription;
                break;
            }
        }

        // Erstelle das Decay-Modell für diese spezifische Resonanz
        EvtThreeBodyDecays decayer;
        auto model = decayer.createDecayModel(resonanceDecayData, false);

        std::cout << "Decay model für " << resonanceName << " erfolgreich erstellt." << std::endl;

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
        // Erweitere die Grenzen leicht, damit der volle Dalitz-Plot sichtbar ist
        double diff = 0.05;
        double s23_plot_min = s23_min - diff;
        double s23_plot_max = s23_max + diff;
        double s13_plot_min = s13_min - diff;
        double s13_plot_max = s13_max + diff;

        // Polarimetrie-Histogramme für jede Komponente und Betrag
        // KORREKTUR: X-Achse bekommt s13-Werte (wird als s23 ausgelesen), Y-Achse bekommt s23-Werte (wird als s13 ausgelesen)
        // Labels entsprechend anpassen, damit sie zum tatsächlichen Inhalt passen
        TH2D *hDalitz2 = new TH2D("dalitz2", "Dalitz Plot; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                  nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
        TH2D *hAlphaX = new TH2D("hAlphaX", "#Xi_{c}, #alpha_{x}; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                 nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
        TH2D *hAlphaY = new TH2D("hAlphaY", "#Xi_{c}, #alpha_{y}; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                 nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
        TH2D *hAlphaZ = new TH2D("hAlphaZ", "#Xi_{c}, #alpha_{z}; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                 nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
        TH2D *hAlphaAbs = new TH2D("hAlphaAbs", "#Xi_{c}, |#alpha|; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                   nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
        TH2D *hItimesAlphaX = new TH2D("hItimesAlphaX", "#Xi_{c}, I * #alpha_{x}; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                       nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
        TH2D *hItimesAlphaY = new TH2D("hItimesAlphaY", "#Xi_{c}, I * #alpha_{y}; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                       nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
        TH2D *hItimesAlphaZ = new TH2D("hItimesAlphaZ", "#Xi_{c}, I * #alpha_{z}; m^{2}(pK) [GeV^{2}]; m^{2}(K#pi) [GeV^{2}]",
                                       nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);

        int valid_points = 0;
        int total_grid_points = nx * ny;

        for (int i = 1; i <= hDalitz2->GetNbinsX(); ++i)
        {
            for (int j = 1; j <= hDalitz2->GetNbinsY(); ++j)
            {
                // KORREKTUR: X-Achse enthält s13-Werte, Y-Achse enthält s23-Werte
                double s23 = hDalitz2->GetXaxis()->GetBinCenter(i);
                double s13 = hDalitz2->GetYaxis()->GetBinCenter(j);
                MandelstamTuple sigma = invariants(mDaug1, mDaug2, mDaug3, mParent, s13, s23);
                double s12 = sigma[2];

                // Kibble-Check: Prüfe ob der Punkt physikalisch erlaubt ist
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
                if (dokibble && !(kibble < 0.0 && inrange))
                {
                    continue;
                }

                valid_points++;

                MandelstamTuple sigma_calc = {s23, s13, s12};
                int reference_frame = 1;

                // Bestimme reference_frame basierend auf dem Resonanznamen
                // K-Resonanzen -> reference_frame 1
                // L-Resonanzen (Lambda) -> reference_frame 2
                // D-Resonanzen (Delta) -> reference_frame 3
                if (resonanceName.find('D') != std::string::npos || resonanceName.find("Δ") != std::string::npos)
                {
                    reference_frame = 3;
                }
                else if (resonanceName.find('L') != std::string::npos || resonanceName.find("Λ") != std::string::npos)
                {
                    reference_frame = 2;
                }
                // else: reference_frame bleibt 1 (für K-Resonanzen)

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

        std::cout << "Kibble check: " << valid_points << " / " << total_grid_points
                  << " points valid (" << (100.0 * valid_points / total_grid_points) << "%)" << std::endl;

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
        TCanvas *cVec = new TCanvas("cVec", "Total Polarimetry Vector Field", 800, 800);
        cVec->SetRightMargin(0.12);

        // Erstelle einen leeren Frame mit den richtigen Achsengrenzen (kein Hintergrund)
        TH2D *hFrame = new TH2D("hFrame", "; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                nx, s23_plot_min, s23_plot_max, ny, s13_plot_min, s13_plot_max);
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

        // --- Zusätzlicher Plot: Intensity mit Polarimetry Vector Field (nur für K(892) und K2(1430)) ---
        if (resonanceName == "K(892)" || resonanceName == "K2(1430)")
        {
            TCanvas *cIntensityVec = new TCanvas("cIntensityVec", "Intensity with Polarimetry Vector Field", 800, 800);
            cIntensityVec->SetRightMargin(0.15);

            // Zeichne Intensität als Hintergrund
            hDalitz2->Draw("COLZ");
            hDalitz2->SetStats(0);
            hDalitz2->SetTitle("");

            // Zeichne Pfeile darüber
            for (int i = 1; i <= hAlphaAbs->GetNbinsX(); i += stride)
            {
                for (int j = 1; j <= hAlphaAbs->GetNbinsY(); j += stride)
                {
                    double s23 = hAlphaX->GetXaxis()->GetBinCenter(i);
                    double s13 = hAlphaX->GetYaxis()->GetBinCenter(j);
                    double ax = hAlphaX->GetBinContent(i, j);
                    double az = hAlphaZ->GetBinContent(i, j);
                    double alpha_abs = hAlphaAbs->GetBinContent(i, j);

                    if (alpha_abs > 1e-3)
                    {
                        double scale = 50.0;
                        double arrow_length = base_arrow_length * scale * (alpha_abs / max_alpha_abs);
                        double dx = arrow_length * az / alpha_abs;
                        double dy = arrow_length * ax / alpha_abs;

                        TArrow *arrow = new TArrow(s23, s13, s23 + dx, s13 + dy, 0.005, "|>");
                        arrow->SetLineColor(kWhite); // Weiße Pfeile für bessere Sichtbarkeit auf Intensität
                        arrow->SetLineWidth(2);
                        arrow->Draw();
                    }
                }
            }

            // Füge Text mit avg_alpha_norm hinzu
            TLatex *text2 = new TLatex();
            text2->SetNDC();
            text2->SetTextSize(0.04);
            text2->SetTextFont(42);
            // text2->SetTextColor(kWhite);
            sprintf(avg_text, "#bar{|#alpha|} = %.3f", avg_alpha_norm);
            text2->DrawLatex(0.6, 0.85, avg_text);

            if (savePlots)
            {
                std::string outputDir = "Plots/Xic/" + fileName;
                cIntensityVec->SaveAs((outputDir + "/intensity_with_vectorfield.png").c_str());
                std::cout << "  → Gespeichert: " << outputDir << "/intensity_with_vectorfield.png" << std::endl;
            }
            delete text2;
            delete cIntensityVec;
        }

        // Canvas für Dalitz und Polarimetrie
        TCanvas *c1 = new TCanvas("c1", "Dalitz Plot", 800, 800);
        c1->cd(1);
        c1->SetRightMargin(0.15);
        hDalitz2->SetTitle("");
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

            // Speichere alle Polarimetrie-Werte
            Polarimetry pol;
            pol.name = resonanceName;
            pol.avg_ax = avg_ax;
            pol.avg_ay = avg_ay;
            pol.avg_az = avg_az;
            pol.avg_alpha_norm = avg_alpha_norm;
            pol.magnitude_from_components = magnitude_from_components;
            pol.theta = theta;
            pol.phi = phi;
            pol.total_intensity = total_weight;
            values.push_back(pol);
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

        auto resonance_end_time = std::chrono::steady_clock::now();
        auto resonance_duration = std::chrono::duration_cast<std::chrono::seconds>(
                                      resonance_end_time - resonance_start_time)
                                      .count();

        std::cout << "\n✓ Resonanz " << resonanceName << " erfolgreich verarbeitet! (Dauer: "
                  << resonance_duration << "s)\n"
                  << std::endl;

    } // Ende der for-Schleife über alle Resonanzen

    std::cout << "\n========================================" << std::endl;
    if (resonancesToProcess.size() == 1)
    {
        std::cout << "Resonanz erfolgreich verarbeitet!" << std::endl;
    }
    else
    {
        std::cout << "Alle " << resonancesToProcess.size() << " Resonanzen erfolgreich verarbeitet!" << std::endl;
    }
    std::cout << "========================================\n"
              << std::endl;

    // ========================================
    // Prepare JSON output structure
    // ========================================
    json outputJson;

    // Store default model values
    for (const auto &pol : values)
    {
        outputJson[pol.name]["default_model"] = {
            {"avg_alpha_x", pol.avg_ax},
            {"avg_alpha_y", pol.avg_ay},
            {"avg_alpha_z", pol.avg_az},
            {"avg_alpha_norm", pol.avg_alpha_norm},
            {"magnitude_from_components", pol.magnitude_from_components},
            {"theta", pol.theta},
            {"phi", pol.phi},
            {"total_intensity", pol.total_intensity}};
        outputJson[pol.name]["alternative_models"] = json::array();
        outputJson[pol.name]["statistical_samples"] = json::array();
    }

    // ========================================
    // Process Alternative Models (if enabled and they exist)
    // ========================================
    if (processModels)
    {
        std::cout << "\n========================================" << std::endl;
        std::cout << "Processing Alternative Models..." << std::endl;
        std::cout << "========================================" << std::endl;

        // Load all alternative models (model1, model2, ..., model31)
        std::vector<std::string> modelFiles;
        for (int i = 1; i <= 31; ++i)
        {
            std::string modelPath = "json/model" + std::to_string(i) + ".json";
            if (fs::exists(modelPath))
            {
                modelFiles.push_back(modelPath);
            }
        }

        std::cout << "Found " << modelFiles.size() << " alternative models." << std::endl;

        // Process all alternative models
        if (!modelFiles.empty())
        {
            int model_counter = 0;
            auto models_start_time = std::chrono::steady_clock::now();

            for (const auto &modelPath : modelFiles)
            {
                std::string modelName = fs::path(modelPath).stem().string();

                // Progress indicator with time estimation
                model_counter++;
                auto current_time = std::chrono::steady_clock::now();
                auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(
                                   current_time - models_start_time)
                                   .count();

                std::cout << "\r[" << model_counter << "/" << modelFiles.size() << "] Processing " << modelName << "...";

                if (model_counter > 1)
                {
                    double avg_time = elapsed / double(model_counter - 1);
                    int remaining = int(avg_time * (modelFiles.size() - model_counter));
                    std::cout << " (verbleibend: ~" << remaining << "s)";
                }
                std::cout << "     " << std::flush;

                // Load model JSON
                std::ifstream modelFile(modelPath);
                if (!modelFile)
                {
                    std::cerr << "\n  Warning: Could not open " << modelPath << std::endl;
                    continue;
                }

                json modelDecayData;
                try
                {
                    modelFile >> modelDecayData;
                }
                catch (const std::exception &e)
                {
                    std::cerr << "\n  Error parsing " << modelPath << ": " << e.what() << std::endl;
                    continue;
                }

                // Extract decay description
                nlohmann::json modelDecDescription;
                for (const auto &dist : modelDecayData["distributions"])
                {
                    if (dist["name"] == "default_model")
                    {
                        modelDecDescription = dist["decay_description"];
                        break;
                    }
                }

                if (modelDecDescription.empty())
                {
                    std::cerr << "\n  Warning: No decay_description found in " << modelName << std::endl;
                    continue;
                }

                // Get masses
                auto final_state = modelDecDescription["kinematics"]["final_state"];
                auto initial_state = modelDecDescription["kinematics"]["initial_state"];
                double mParent = initial_state["mass"];
                double mDaug1 = final_state[0]["mass"];
                double mDaug2 = final_state[1]["mass"];
                double mDaug3 = final_state[2]["mass"];

                double s23_min = pow(mDaug2 + mDaug3, 2);
                double s23_max = pow(mParent - mDaug1, 2);
                double s13_min = pow(mDaug1 + mDaug3, 2);
                double s13_max = pow(mParent - mDaug2, 2);

                // Process each resonance
                for (const auto &resonanceName : resonancesToProcess)
                {
                    // Create filtered decay description for this resonance
                    nlohmann::json filteredDecDescription = modelDecDescription;
                    nlohmann::json filteredChains = nlohmann::json::array();

                    for (const auto &chain : modelDecDescription["chains"])
                    {
                        if (chain["name"] == resonanceName)
                        {
                            filteredChains.push_back(chain);
                        }
                    }

                    if (filteredChains.empty())
                    {
                        continue;
                    }

                    filteredDecDescription["chains"] = filteredChains;

                    // Create decay model
                    nlohmann::json resonanceDecayData = modelDecayData;
                    for (auto &dist : resonanceDecayData["distributions"])
                    {
                        if (dist["name"] == "default_model")
                        {
                            dist["decay_description"] = filteredDecDescription;
                            break;
                        }
                    }

                    EvtThreeBodyDecays decayer;
                    auto model = decayer.createDecayModel(resonanceDecayData, false);

                    // Determine reference frame
                    int reference_frame = 1;
                    if (resonanceName.find('D') != std::string::npos || resonanceName.find("Δ") != std::string::npos)
                    {
                        reference_frame = 3;
                    }
                    else if (resonanceName.find('L') != std::string::npos || resonanceName.find("Λ") != std::string::npos)
                    {
                        reference_frame = 2;
                    }

                    // Calculate polarimetry on grid
                    int nx = 200;
                    int ny = 200;
                    double weighted_ax = 0.0;
                    double weighted_ay = 0.0;
                    double weighted_az = 0.0;
                    double weighted_alpha_sq = 0.0;
                    double total_weight = 0.0;

                    for (int i = 0; i < nx; ++i)
                    {
                        for (int j = 0; j < ny; ++j)
                        {
                            double s23 = s23_min + (s23_max - s23_min) * i / (nx - 1.0);
                            double s13 = s13_min + (s13_max - s13_min) * j / (ny - 1.0);
                            double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

                            MandelstamTuple sigma_calc = {s23, s13, s12};

                            double intensity = model->intensity(sigma_calc, reference_frame);
                            if (intensity > 0 && !std::isnan(intensity))
                            {
                                auto alpha = compute_polarimetry(sigma_calc, model.get(), reference_frame);

                                if (!std::isnan(alpha[0]) && !std::isnan(alpha[1]) && !std::isnan(alpha[2]))
                                {
                                    weighted_ax += intensity * alpha[0];
                                    weighted_ay += intensity * alpha[1];
                                    weighted_az += intensity * alpha[2];
                                    weighted_alpha_sq += intensity * (alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2]);
                                    total_weight += intensity;
                                }
                            }
                        }
                    }

                    if (total_weight > 0)
                    {
                        double avg_ax = weighted_ax / total_weight;
                        double avg_ay = weighted_ay / total_weight;
                        double avg_az = weighted_az / total_weight;
                        double avg_alpha_norm = std::sqrt(weighted_alpha_sq / total_weight);
                        double magnitude = std::sqrt(avg_ax * avg_ax + avg_ay * avg_ay + avg_az * avg_az);
                        double theta = std::acos(avg_az / magnitude);
                        double phi = M_PI - std::atan2(avg_ay, -avg_ax);

                        // Store in JSON
                        json modelEntry = {
                            {"model_name", modelName},
                            {"avg_alpha_x", avg_ax},
                            {"avg_alpha_y", avg_ay},
                            {"avg_alpha_z", avg_az},
                            {"avg_alpha_norm", avg_alpha_norm},
                            {"magnitude_from_components", magnitude},
                            {"theta", theta},
                            {"phi", phi},
                            {"total_intensity", total_weight}};
                        outputJson[resonanceName]["alternative_models"].push_back(modelEntry);
                    }
                }
            }
            std::cout << "\r[" << modelFiles.size() << "/" << modelFiles.size() << "] All alternative models processed!" << std::endl;
        }
        else
        {
            std::cout << "No alternative models found." << std::endl;
        }
    }
    else
    {
        std::cout << "\n========================================" << std::endl;
        std::cout << "Skipping alternative models (--skip-models)" << std::endl;
        std::cout << "========================================" << std::endl;
    }

    // ========================================
    // Process Statistical Bootstrap Samples (if enabled and they exist)
    // ========================================
    if (processStat)
    {
        std::cout << "\n========================================" << std::endl;
        std::cout << "Processing Statistical Bootstrap Samples..." << std::endl;
        std::cout << "========================================" << std::endl;

        std::vector<std::string> statSampleFiles;
        for (int i = 0; i < 100; ++i)
        {
            std::string statPath = "json/stat_json/model_sample_" + std::to_string(i) + ".json";
            if (fs::exists(statPath))
            {
                statSampleFiles.push_back(statPath);
            }
        }

        std::cout << "Found " << statSampleFiles.size() << " statistical samples." << std::endl;

        // Process statistical samples
        if (!statSampleFiles.empty())
        {
            int sample_counter = 0;
            auto samples_start_time = std::chrono::steady_clock::now();

            for (const auto &statPath : statSampleFiles)
            {
                std::string sampleName = fs::path(statPath).stem().string();

                // Progress indicator with time estimation (update every 10 samples)
                sample_counter++;
                if (sample_counter % 10 == 0 || sample_counter == 1)
                {
                    auto current_time = std::chrono::steady_clock::now();
                    auto elapsed = std::chrono::duration_cast<std::chrono::seconds>(
                                       current_time - samples_start_time)
                                       .count();

                    std::cout << "\r[" << sample_counter << "/" << statSampleFiles.size() << "] Processing " << sampleName << "...";

                    if (sample_counter > 1)
                    {
                        double avg_time = elapsed / double(sample_counter - 1);
                        int remaining = int(avg_time * (statSampleFiles.size() - sample_counter));
                        std::cout << " (verbleibend: ~" << remaining << "s)";
                    }
                    std::cout << "     " << std::flush;
                }

                // Load stat sample JSON
                std::ifstream statFile(statPath);
                if (!statFile)
                {
                    continue;
                }

                json statDecayData;
                try
                {
                    statFile >> statDecayData;
                }
                catch (const std::exception &e)
                {
                    continue;
                }

                // Extract decay description
                nlohmann::json statDecDescription;
                for (const auto &dist : statDecayData["distributions"])
                {
                    if (dist["name"] == "default_model")
                    {
                        statDecDescription = dist["decay_description"];
                        break;
                    }
                }

                if (statDecDescription.empty())
                {
                    continue;
                }

                // Get masses
                auto final_state = statDecDescription["kinematics"]["final_state"];
                auto initial_state = statDecDescription["kinematics"]["initial_state"];
                double mParent = initial_state["mass"];
                double mDaug1 = final_state[0]["mass"];
                double mDaug2 = final_state[1]["mass"];
                double mDaug3 = final_state[2]["mass"];

                double s23_min = pow(mDaug2 + mDaug3, 2);
                double s23_max = pow(mParent - mDaug1, 2);
                double s13_min = pow(mDaug1 + mDaug3, 2);
                double s13_max = pow(mParent - mDaug2, 2);

                // Process each resonance
                for (const auto &resonanceName : resonancesToProcess)
                {
                    // Create filtered decay description for this resonance
                    nlohmann::json filteredDecDescription = statDecDescription;
                    nlohmann::json filteredChains = nlohmann::json::array();

                    for (const auto &chain : statDecDescription["chains"])
                    {
                        if (chain["name"] == resonanceName)
                        {
                            filteredChains.push_back(chain);
                        }
                    }

                    if (filteredChains.empty())
                    {
                        continue;
                    }

                    filteredDecDescription["chains"] = filteredChains;

                    // Create decay model
                    nlohmann::json resonanceDecayData = statDecayData;
                    for (auto &dist : resonanceDecayData["distributions"])
                    {
                        if (dist["name"] == "default_model")
                        {
                            dist["decay_description"] = filteredDecDescription;
                            break;
                        }
                    }

                    EvtThreeBodyDecays decayer;
                    auto model = decayer.createDecayModel(resonanceDecayData, false);

                    // Determine reference frame
                    int reference_frame = 1;
                    if (resonanceName.find('D') != std::string::npos || resonanceName.find("Δ") != std::string::npos)
                    {
                        reference_frame = 3;
                    }
                    else if (resonanceName.find('L') != std::string::npos || resonanceName.find("Λ") != std::string::npos)
                    {
                        reference_frame = 2;
                    }

                    // Calculate polarimetry on grid
                    int nx = 200;
                    int ny = 200;
                    double weighted_ax = 0.0;
                    double weighted_ay = 0.0;
                    double weighted_az = 0.0;
                    double weighted_alpha_sq = 0.0;
                    double total_weight = 0.0;

                    for (int i = 0; i < nx; ++i)
                    {
                        for (int j = 0; j < ny; ++j)
                        {
                            double s23 = s23_min + (s23_max - s23_min) * i / (nx - 1.0);
                            double s13 = s13_min + (s13_max - s13_min) * j / (ny - 1.0);
                            double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

                            MandelstamTuple sigma_calc = {s23, s13, s12};

                            double intensity = model->intensity(sigma_calc, reference_frame);
                            if (intensity > 0 && !std::isnan(intensity))
                            {
                                auto alpha = compute_polarimetry(sigma_calc, model.get(), reference_frame);

                                if (!std::isnan(alpha[0]) && !std::isnan(alpha[1]) && !std::isnan(alpha[2]))
                                {
                                    weighted_ax += intensity * alpha[0];
                                    weighted_ay += intensity * alpha[1];
                                    weighted_az += intensity * alpha[2];
                                    weighted_alpha_sq += intensity * (alpha[0] * alpha[0] + alpha[1] * alpha[1] + alpha[2] * alpha[2]);
                                    total_weight += intensity;
                                }
                            }
                        }
                    }

                    if (total_weight > 0)
                    {
                        double avg_ax = weighted_ax / total_weight;
                        double avg_ay = weighted_ay / total_weight;
                        double avg_az = weighted_az / total_weight;
                        double avg_alpha_norm = std::sqrt(weighted_alpha_sq / total_weight);
                        double magnitude = std::sqrt(avg_ax * avg_ax + avg_ay * avg_ay + avg_az * avg_az);
                        double theta = std::acos(avg_az / magnitude);
                        double phi = M_PI - std::atan2(avg_ay, -avg_ax);

                        // Store in JSON
                        json sampleEntry = {
                            {"sample_name", sampleName},
                            {"avg_alpha_x", avg_ax},
                            {"avg_alpha_y", avg_ay},
                            {"avg_alpha_z", avg_az},
                            {"avg_alpha_norm", avg_alpha_norm},
                            {"magnitude_from_components", magnitude},
                            {"theta", theta},
                            {"phi", phi},
                            {"total_intensity", total_weight}};
                        outputJson[resonanceName]["statistical_samples"].push_back(sampleEntry);
                    }
                }
            }
            std::cout << "\r[" << statSampleFiles.size() << "/" << statSampleFiles.size() << "] All statistical samples processed!" << std::endl;
        }
        else
        {
            std::cout << "No statistical samples found." << std::endl;
        }
    }
    else
    {
        std::cout << "\n========================================" << std::endl;
        std::cout << "Skipping statistical samples (--skip-stat)" << std::endl;
        std::cout << "========================================" << std::endl;
    }

    // ========================================
    // Save JSON output (if enabled)
    // ========================================
    if (saveJson)
    {
        std::string outputPath = "json/resonance_polarimetry_data.json";
        std::ofstream outputFile(outputPath);
        if (!outputFile)
        {
            std::cerr << "Error: Could not create output file " << outputPath << std::endl;
        }
        else
        {
            outputFile << outputJson.dump(2) << std::endl;
            outputFile.close();
            std::cout << "\n========================================" << std::endl;
            std::cout << "Polarimetry data saved to: " << outputPath << std::endl;
            std::cout << "========================================" << std::endl;
        }
    }
    else
    {
        std::cout << "\n========================================" << std::endl;
        std::cout << "JSON output skipped (--skip-json)" << std::endl;
        std::cout << "========================================" << std::endl;
    }

    // ========================================
    // Summary
    // ========================================
    std::cout << "\n========================================" << std::endl;
    std::cout << "Summary - Default Model Values" << std::endl;
    std::cout << "========================================" << std::endl;

    for (const auto &e : values)
    {
        std::cout << e.name << ": α_z = " << std::fixed << std::setprecision(1)
                  << (e.avg_az * 1e3) << " × 10^-3, |α| = " << (e.avg_alpha_norm * 1e3) << " × 10^-3" << std::endl;
    }

    std::cout << "\n========================================" << std::endl;
    std::cout << "Data saved successfully!" << std::endl;
    if (saveJson)
    {
        std::cout << "Use a separate tool to calculate uncertainties from json/resonance_polarimetry_alt_models.json" << std::endl;
    }
    std::cout << "========================================" << std::endl;

    return 0;
}
