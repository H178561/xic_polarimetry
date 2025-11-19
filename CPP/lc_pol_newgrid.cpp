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
#include "TStyle.h"
#include "TColor.h"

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

// Funktion zum Setzen der ROOT Rainbow-Palette mit fließenden Übergängen
void SetSmoothRainbowPalette() {
    gStyle->SetPalette(kRainBow);
    gStyle->SetNumberContours(255);  // Viele Konturen für glatte Übergänge
}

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

    // std::string jsonFilePath = "/home/hvdsmagt/Julia/polarimetry/data/lc2ppik-lhcb-2683025(1).json";
    std::string jsonFilePath = "json/lc2ppik-lhcb-2683025(1).json";

    // JSON-Datei laden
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

    std::cout << "Loaded JSON data: " << decayData.dump(1) << std::endl;

    auto model = decayer.createDecayModel(decayData);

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
    TH2D *hAlphaX = new TH2D("hAlphaX", "L_{c}, #alpha_{x}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                             nx, s23_min, s23_max, ny, s13_min, s13_max);
    TH2D *hAlphaY = new TH2D("hAlphaY", "L_{c}, #alpha_{y}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                             nx, s23_min, s23_max, ny, s13_min, s13_max);
    TH2D *hAlphaZ = new TH2D("hAlphaZ", "L_{c}, #alpha_{z}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                             nx, s23_min, s23_max, ny, s13_min, s13_max);
    TH2D *hAlphaAbs = new TH2D("hAlphaAbs", "L_{c}, |#alpha|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                               nx, s23_min, s23_max, ny, s13_min, s13_max);
    TH2D *hItimesAlphaX = new TH2D("hItimesAlphaX", "L_{c}, I *  #alpha_{x}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, s23_min, s23_max, ny, s13_min, s13_max);
    TH2D *hItimesAlphaY = new TH2D("hItimesAlphaY", "L_{c}, I * #alpha_{y}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, s23_min, s23_max, ny, s13_min, s13_max);
    TH2D *hItimesAlphaZ = new TH2D("hItimesAlphaZ", "L_{c}, I * #alpha_{z}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, s23_min, s23_max, ny, s13_min, s13_max);

    // Initialisiere I*Alpha Histogramme mit Wert außerhalb der erwarteten Range
    for (int ib = 1; ib <= hItimesAlphaX->GetNbinsX(); ++ib)
    {
        for (int jb = 1; jb <= hItimesAlphaX->GetNbinsY(); ++jb)
        {
            hItimesAlphaX->SetBinContent(ib, jb, -99999);
            hItimesAlphaY->SetBinContent(ib, jb, -99999);
            hItimesAlphaZ->SetBinContent(ib, jb, -99999);
        }
    }

    // NEW GRID METHOD - Fixed grid like Julia with Kibble check
    std::cout << "Using new grid method (fixed grid with Kibble check)..." << std::endl;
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

    std::cout << "Grid calculation complete: " << valid_points << " / " << total_grid_points
              << " valid points (" << (100.0 * valid_points / total_grid_points) << "%)" << std::endl;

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

    // --- Total Polarimetry Vector Field (Quiver-Plot-ähnlich) ---
    // Vektorfeld ohne Hintergrund (nur Pfeile), eingefärbt nach Länge
    TCanvas *cVec = new TCanvas("cVec", "Total Polarimetry Vector Field", 900, 800);
    cVec->SetRightMargin(0.15);

    // Erstelle einen leeren Frame mit den richtigen Achsengrenzen
    TH2D *hFrame = new TH2D("hFrame", "; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                            nx, s23_min, s23_max, ny, s13_min, s13_max);
    hFrame->SetStats(0);
    hFrame->Draw();

    // Pfeile nur auf grobem Raster, damit es übersichtlich bleibt
    int stride = 6; // alle 6 Bins ein Pfeil
    bool printed = false;
    // Finde den maximalen |α|-Wert für Normierung (wie in Python)
    double max_alpha_abs = hAlphaAbs->GetMaximum();
    double base_arrow_length = 0.15 * (hAlphaAbs->GetXaxis()->GetXmax() - hAlphaAbs->GetXaxis()->GetXmin()) / hAlphaAbs->GetNbinsX();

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
                // Python mapping: X-axis = z-component, Y-axis = x-component
                // (see plot_polarimetry_field in Python notebook)
                // Pfeil-Länge proportional zu |α| wie in Python quiver plot
                double scale = 50.0; // Skalenfaktor für Pfeil-Länge

                double arrow_length = base_arrow_length * scale * (alpha_abs / max_alpha_abs);
                double dx = arrow_length * az / alpha_abs; // z-component as X-direction
                double dy = arrow_length * ax / alpha_abs; // x-component as Y-direction
                if (!printed)
                {
                    std::cout << "At (s13, s23)=(" << s13 << ", " << s23 << "): |α|=" << alpha_abs
                              << ", αx=" << ax << ", αz=" << az
                              << " -> arrow (dx, dy)=(" << dx << ", " << dy << ")" << std::endl;
                    printed = true;
                }

                TArrow *arrow_K = new TArrow(s13, s23, s13 + dx, s23 + dy, 0.005, "|>");
                // Pfeil-Farbe und -dicke auch abhängig von |α|
                arrow_K->SetLineColor(kBlack);
                arrow_K->SetLineWidth(1 + (int)(3 * alpha_abs / max_alpha_abs)); // Dicke 1-4
                arrow_K->Draw();
            }
        }
    }

    cVec->SaveAs("Plots/Lc_newgrid/polarimetry_vectorfield_lc.png");
    delete hFrame;
    delete cVec;

    // Canvas für Dalitz und Polarimetrie
    TCanvas *c1 = new TCanvas("c1", "Dalitz Plot", 800, 600);
    c1->cd(1);
    hDalitz2->Draw("COLZ");

    c1->SaveAs("Plots/Lc_newgrid/dalitz_plot_lc.png");
    delete c1;
    delete hDalitz;

    // Canvas für Polarimetrie-Komponenten mit einheitlicher Skala
    // Setze Bins außerhalb des Dalitz-Bereichs auf einen Wert, der nicht gezeichnet wird
    for (int ib = 1; ib <= hAlphaX->GetNbinsX(); ++ib)
    {
        for (int jb = 1; jb <= hAlphaX->GetNbinsY(); ++jb)
        {
            if (hDalitz2->GetBinContent(ib, jb) == 0)
            {
                // Setze auf -999 als Marker für "nicht zeichnen"
                hAlphaX->SetBinContent(ib, jb, -999);
                hAlphaY->SetBinContent(ib, jb, -999);
                hAlphaZ->SetBinContent(ib, jb, -999);
            }
        }
    }

    // Finde globales Min/Max für Alpha-Komponenten (nur nicht-null Bins)
    double alpha_min = 1e10;
    double alpha_max = -1e10;
    for (int ib = 1; ib <= hAlphaX->GetNbinsX(); ++ib)
    {
        for (int jb = 1; jb <= hAlphaX->GetNbinsY(); ++jb)
        {
            if (hDalitz2->GetBinContent(ib, jb) > 0)
            {
                alpha_min = std::min({alpha_min, hAlphaX->GetBinContent(ib, jb),
                                      hAlphaY->GetBinContent(ib, jb),
                                      hAlphaZ->GetBinContent(ib, jb)});
                alpha_max = std::max({alpha_max, hAlphaX->GetBinContent(ib, jb),
                                      hAlphaY->GetBinContent(ib, jb),
                                      hAlphaZ->GetBinContent(ib, jb)});
            }
        }
    }
    double alpha_range = std::max(std::abs(alpha_min), std::abs(alpha_max));

    // Setze die Rainbow-Palette mit glatten Übergängen
    SetSmoothRainbowPalette();

    TCanvas *cAlpha = new TCanvas("cAlpha", "", 1200, 400);
    cAlpha->Divide(3, 1);
    cAlpha->cd(1);
    gPad->SetRightMargin(0.15);
    hAlphaX->GetZaxis()->SetRangeUser(-alpha_range, alpha_range);
    hAlphaX->SetMinimum(-alpha_range);
    hAlphaX->SetMaximum(alpha_range);
    hAlphaX->SetStats(0);
    hAlphaX->Draw("COLZ");
    cAlpha->cd(2);
    gPad->SetRightMargin(0.15);
    hAlphaY->GetZaxis()->SetRangeUser(-alpha_range, alpha_range);
    hAlphaY->SetMinimum(-alpha_range);
    hAlphaY->SetMaximum(alpha_range);
    hAlphaY->SetStats(0);
    hAlphaY->Draw("COLZ");
    cAlpha->cd(3);
    gPad->SetRightMargin(0.15);
    hAlphaZ->GetZaxis()->SetRangeUser(-alpha_range, alpha_range);
    hAlphaZ->SetMinimum(-alpha_range);
    hAlphaZ->SetMaximum(alpha_range);
    hAlphaZ->SetStats(0);
    hAlphaZ->Draw("COLZ");
    cAlpha->SaveAs("Plots/Lc_newgrid/polarimetry_components_lc.png");
    delete cAlpha;

    // Canvas für I * Alpha mit einheitlicher Skala
    // Finde globales Min/Max für I*Alpha-Komponenten (nur gültige Bins)
    double Ialpha_min = 1e10;
    double Ialpha_max = -1e10;
    for (int ib = 1; ib <= hItimesAlphaX->GetNbinsX(); ++ib)
    {
        for (int jb = 1; jb <= hItimesAlphaX->GetNbinsY(); ++jb)
        {
            if (hDalitz2->GetBinContent(ib, jb) > 0)
            {
                Ialpha_min = std::min({Ialpha_min, hItimesAlphaX->GetBinContent(ib, jb),
                                       hItimesAlphaY->GetBinContent(ib, jb),
                                       hItimesAlphaZ->GetBinContent(ib, jb)});
                Ialpha_max = std::max({Ialpha_max, hItimesAlphaX->GetBinContent(ib, jb),
                                       hItimesAlphaY->GetBinContent(ib, jb),
                                       hItimesAlphaZ->GetBinContent(ib, jb)});
            }
        }
    }
    double Ialpha_range = std::max(std::abs(Ialpha_min), std::abs(Ialpha_max));

    // Setze die Rainbow-Palette mit glatten Übergängen
    SetSmoothRainbowPalette();

    TCanvas *cIalpha = new TCanvas("cIalpha", "I * Alpha", 1200, 400);
    cIalpha->Divide(3, 1);
    cIalpha->cd(1);
    gPad->SetRightMargin(0.15);
    hItimesAlphaX->GetZaxis()->SetRangeUser(-Ialpha_range, Ialpha_range);
    hItimesAlphaX->SetMinimum(-Ialpha_range);
    hItimesAlphaX->SetMaximum(Ialpha_range);
    hItimesAlphaX->SetStats(0);
    hItimesAlphaX->Draw("COLZ");
    cIalpha->cd(2);
    gPad->SetRightMargin(0.15);
    hItimesAlphaY->GetZaxis()->SetRangeUser(-Ialpha_range, Ialpha_range);
    hItimesAlphaY->SetMinimum(-Ialpha_range);
    hItimesAlphaY->SetMaximum(Ialpha_range);
    hItimesAlphaY->SetStats(0);
    hItimesAlphaY->Draw("COLZ");
    cIalpha->cd(3);
    gPad->SetRightMargin(0.15);
    hItimesAlphaZ->GetZaxis()->SetRangeUser(-Ialpha_range, Ialpha_range);
    hItimesAlphaZ->SetMinimum(-Ialpha_range);
    hItimesAlphaZ->SetMaximum(Ialpha_range);
    hItimesAlphaZ->SetStats(0);
    hItimesAlphaZ->Draw("COLZ");
    cIalpha->SaveAs("Plots/Lc_newgrid/polarimetry_Ialpha_lc.png");

    // Canvas für Betrag
    TCanvas *cAbs = new TCanvas("cAbs", "|Alpha|", 800, 600);
    hAlphaAbs->Draw("COLZ");
    hAlphaAbs->SetTitle("L_{c} |#alpha_{x}|, Z: |#alpha_{z}|");
    cAbs->SaveAs("Plots/Lc_newgrid/polarimetry_abs_lc.png");
    delete cAbs;

    // Speicher freigeben
    delete hAlphaX;
    delete hAlphaY;
    delete hAlphaZ;
    delete hAlphaAbs;
    delete hDalitz2;
}
