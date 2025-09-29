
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

inline double lambda(double x, double y, double z)
{
    return x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z;
}

int main(int argc, char const *argv[])
{

    std::string jsonFilePath = "/home/hvdsmagt/Julia/polarimetry/data/xic/xic2pKpi-model_final.json";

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

    int N1 = 200;
    int N2 = 200;

    // list for all dalitz points
    std::vector<MandelstamTuple> dalitzPoints;
    std::vector<Tensor4Dcomp> amplitudes;
    std::vector<double> intensities;
    // Loop over all Dalitz points in mParent rest frame

    TH2D *hDalitz = new TH2D("hDalitz", "Dalitz Plot; s_{12} [GeV^{2}]; s_{23} [GeV^{2}]", N1 + 1, s12_min, s12_max, N2 + 1, s23_min, s23_max);

    for (int i = 0; i <= N1; i++)
    {
        double s12 = s12_min + i * (s12_max - s12_min) / N1;

        double num = (mParent * mParent - mDaug3 * mDaug3 - s12) * (s12 - mDaug1 * mDaug1 + mDaug2 * mDaug2);
        double rad2 = lambda(mParent * mParent, s12, mDaug3 * mDaug3);
        double rad1 = lambda(s12, mDaug1 * mDaug1, mDaug2 * mDaug2);

        double s23_min_dyn = (mDaug2 * mDaug2 + mDaug3 * mDaug3 + (1.0 / (2.0 * s12)) * (num - sqrt(rad1 * rad2)));
        double s23_max_dyn = (mDaug2 * mDaug2 + mDaug3 * mDaug3 + (1.0 / (2.0 * s12)) * (num + sqrt(rad1 * rad2)));

        for (int j = 0; j <= N2; j++)
        {
            double s23 = s23_min_dyn + j * (s23_max_dyn - s23_min_dyn) / N2;
            double s13 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s12 - s23;

            MandelstamTuple mandelstam = {s12, s23, s13};

            MandelstamTuple mandelstam_calc = {s23, s13, s12};
            dalitzPoints.push_back(mandelstam);

            Tensor4Dcomp amplitude = model->amplitude4d(mandelstam_calc, 1);
            amplitudes.push_back(amplitude);

            double modelintensity = model->intensity(mandelstam_calc, 1);
            intensities.push_back(modelintensity);
        }
    }

    // plot Dalitz with points from list

    for (size_t idx = 0; idx < dalitzPoints.size(); ++idx)
    {
        double s12 = dalitzPoints[idx][0];
        double s23 = dalitzPoints[idx][1];
        double intensity = intensities[idx];
        int binX = hDalitz->GetXaxis()->FindBin(s12);
        int binY = hDalitz->GetYaxis()->FindBin(s23);
        hDalitz->SetBinContent(binX, binY, intensity);
    }

    // Draw the Dalitz plot
    TCanvas *c1 = new TCanvas("c1", "Dalitz Plot", 800, 600);
    hDalitz->Draw("COLZ");

    // Save plot as PNG and PDF
    c1->SaveAs("dalitz_plot.png");
    c1->SaveAs("dalitz_plot.pdf");
    delete c1;
    delete hDalitz;
}
