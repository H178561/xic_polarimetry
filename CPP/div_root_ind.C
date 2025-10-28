#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TArrow.h"
#include "TLatex.h"
#include <iostream>
#include <vector>
#include <string>
#include <cmath>

void div_root_ind()
{
    gStyle->SetOptStat(0);

    // Liste aller verfügbaren Modelle
    std::vector<std::string> models = {
        "model0", "model1", "model2", "model3", "model4", "model5",
        "model6", "model7", "model8", "model9", "model10", "model11",
        "model12", "model13", "model14", "model15", "model16", "model17",
        "model18", "model19", "model20", "model21", "model22", "model23", "model24",
        "model25", "model26",
        "model27", "model28", "model29",
        "model30", "model31"};

    std::cout << "Loading model histograms..." << std::endl;

    // Referenzmodell (model0) laden
    std::string refFileName = "Root/model0polarimetry_histograms.root";
    TFile *refFile = TFile::Open(refFileName.c_str());
    if (!refFile || refFile->IsZombie())
    {
        std::cerr << "Error: Could not open reference file " << refFileName << std::endl;
        return;
    }

    TH2D *hRefAlphaX = (TH2D *)refFile->Get("hAlphaX");
    TH2D *hRefAlphaY = (TH2D *)refFile->Get("hAlphaY");
    TH2D *hRefAlphaZ = (TH2D *)refFile->Get("hAlphaZ");

    TH2D *hDalitz = (TH2D *)refFile->Get("dalitz2");

    if (!hRefAlphaX || !hRefAlphaY || !hRefAlphaZ || !hDalitz)
    {
        std::cerr << "Error: Could not load reference histograms from " << refFileName << std::endl;
        refFile->Close();
        return;
    }

    // Histogramme für Unsicherheitsberechnung erstellen
    int nx = hRefAlphaX->GetNbinsX();
    int ny = hRefAlphaX->GetNbinsY();
    double xmin = hRefAlphaX->GetXaxis()->GetXmin();
    double xmax = hRefAlphaX->GetXaxis()->GetXmax();
    double ymin = hRefAlphaX->GetYaxis()->GetXmin();
    double ymax = hRefAlphaX->GetYaxis()->GetXmax();

    // Histogramme für Standardabweichungen (intensitäts-normiert)
    TH2D *hUncertaintyX = new TH2D("hUncertaintyX",
                                   "Model Uncertainty #alpha_{x}/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hUncertaintyY = new TH2D("hUncertaintyY",
                                   "Model Uncertainty #alpha_{y}/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hUncertaintyZ = new TH2D("hUncertaintyZ",
                                   "Model Uncertainty #alpha_{z}/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hUncertaintyTotal = new TH2D("hUncertaintyTotal",
                                       "Total Model Uncertainty |#Delta#alpha/I|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                       nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hMaxDeviation = new TH2D("hMaxDeviation",
                                   "Maximum Deviation from model0 (#alpha/I); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    // Vektoren zum Speichern der Werte für jedes Bin
    std::vector<std::vector<std::vector<double>>> alphaX_values(nx + 1,
                                                                std::vector<std::vector<double>>(ny + 1));
    std::vector<std::vector<std::vector<double>>> alphaY_values(nx + 1,
                                                                std::vector<std::vector<double>>(ny + 1));
    std::vector<std::vector<std::vector<double>>> alphaZ_values(nx + 1,
                                                                std::vector<std::vector<double>>(ny + 1));

    // Alle Modelle (außer model0) laden und Werte sammeln
    for (const auto &modelName : models)
    {
        if (modelName == "model0")
            continue; // Referenzmodell überspringen

        std::string fileName = "Root/" + modelName + "polarimetry_histograms.root";
        TFile *file = TFile::Open(fileName.c_str());

        if (!file || file->IsZombie())
        {
            std::cout << "Warning: Could not open " << fileName << ", skipping..." << std::endl;
            continue;
        }

        TH2D *hAlphaX = (TH2D *)file->Get("hAlphaX");
        TH2D *hAlphaY = (TH2D *)file->Get("hAlphaY");
        TH2D *hAlphaZ = (TH2D *)file->Get("hAlphaZ");

        if (!hAlphaX || !hAlphaY || !hAlphaZ)
        {
            std::cout << "Warning: Could not load histograms from " << fileName << ", skipping..." << std::endl;
            file->Close();
            continue;
        }

        std::cout << "Loaded " << modelName << std::endl;

        // Dalitz-Histogramm für Intensität laden
        TH2D *hModelDalitz = (TH2D *)file->Get("dalitz2");
        if (!hModelDalitz)
        {
            std::cout << "Warning: Could not load Dalitz histogram from " << fileName << ", using reference Dalitz" << std::endl;
            hModelDalitz = hDalitz; // Fallback auf Referenz-Dalitz
        }

        // Werte für jedes Bin sammeln
        for (int i = 1; i <= nx; ++i)
        {
            for (int j = 1; j <= ny; ++j)
            {
                double alphaX = hAlphaX->GetBinContent(i, j);
                double alphaY = hAlphaY->GetBinContent(i, j);
                double alphaZ = hAlphaZ->GetBinContent(i, j);
                double intensity = hModelDalitz->GetBinContent(i, j);

                // Normierung durch Intensität (falls Intensität > 0)
                if (intensity > 1e-10 && !std::isnan(intensity))
                {
                    alphaX /= intensity;
                    alphaY /= intensity;
                    alphaZ /= intensity;
                }
                else
                {
                    // Wenn Intensität zu klein oder NaN, Bin überspringen
                    continue;
                }

                // Nur physikalische Werte speichern (nicht NaN, nicht 0)
                if (!std::isnan(alphaX) && !std::isnan(alphaY) && !std::isnan(alphaZ) &&
                    (alphaX != 0.0 || alphaY != 0.0 || alphaZ != 0.0))
                {
                    alphaX_values[i][j].push_back(alphaX);
                    alphaY_values[i][j].push_back(alphaY);
                    alphaZ_values[i][j].push_back(alphaZ);
                }
            }
        }

        file->Close();
    }

    std::cout << "Calculating model uncertainties..." << std::endl;

    // Unsicherheiten berechnen: Standardabweichung der Abweichungen vom Referenzmodell
    for (int i = 1; i <= nx; ++i)
    {
        for (int j = 1; j <= ny; ++j)
        {
            double refX = hRefAlphaX->GetBinContent(i, j);
            double refY = hRefAlphaY->GetBinContent(i, j);
            double refZ = hRefAlphaZ->GetBinContent(i, j);
            double refIntensity = hDalitz->GetBinContent(i, j);

            // Referenzwerte durch Intensität normieren
            if (refIntensity > 1e-10 && !std::isnan(refIntensity))
            {
                refX /= refIntensity;
                refY /= refIntensity;
                refZ /= refIntensity;
            }
            else
            {
                continue; // Bin überspringen wenn Intensität zu klein
            }

            std::vector<double> &valsX = alphaX_values[i][j];
            std::vector<double> &valsY = alphaY_values[i][j];
            std::vector<double> &valsZ = alphaZ_values[i][j];

            if (valsX.empty() || std::isnan(refX) || std::isnan(refY) || std::isnan(refZ))
            {
                continue;
            }

            // Berechne quadratische Abweichungen vom Referenzmodell
            double sumSqDiffX = 0.0;
            double sumSqDiffY = 0.0;
            double sumSqDiffZ = 0.0;
            double maxDeviationTotal = 0.0;
            int count = valsX.size();

            for (int k = 0; k < count; ++k)
            {
                double diffX = valsX[k] - refX;
                double diffY = valsY[k] - refY;
                double diffZ = valsZ[k] - refZ;
                sumSqDiffX += diffX * diffX;
                sumSqDiffY += diffY * diffY;
                sumSqDiffZ += diffZ * diffZ;

                // Berechne |Δα| = sqrt(ΔαX² + ΔαY² + ΔαZ²) für dieses Modell
                double deviationTotal = std::sqrt(diffX * diffX + diffY * diffY + diffZ * diffZ);
                if (deviationTotal > maxDeviationTotal)
                {
                    maxDeviationTotal = deviationTotal;
                }
            }

            // RMS der Abweichungen als Modellunsicherheit
            double uncX = (count > 0) ? std::sqrt(sumSqDiffX / count) : 0.0;
            double uncY = (count > 0) ? std::sqrt(sumSqDiffY / count) : 0.0;
            double uncZ = (count > 0) ? std::sqrt(sumSqDiffZ / count) : 0.0;
            double uncTotal = std::sqrt(uncX * uncX + uncY * uncY + uncZ * uncZ);

            hUncertaintyX->SetBinContent(i, j, uncX);
            hUncertaintyY->SetBinContent(i, j, uncY);
            hUncertaintyZ->SetBinContent(i, j, uncZ);
            hUncertaintyTotal->SetBinContent(i, j, uncTotal);
            hMaxDeviation->SetBinContent(i, j, maxDeviationTotal);
        }
    }

    std::cout << "Creating plots..." << std::endl;

    // Plots erstellen
    TCanvas *c1 = new TCanvas("c1", "Model Uncertainties", 1500, 2000);
    c1->Divide(2, 3);

    c1->cd(1);
    gPad->SetRightMargin(0.15);
    hUncertaintyX->Draw("COLZ");

    c1->cd(2);
    gPad->SetRightMargin(0.15);
    hUncertaintyY->Draw("COLZ");

    c1->cd(3);
    gPad->SetRightMargin(0.15);
    hUncertaintyZ->Draw("COLZ");

    c1->cd(4);
    gPad->SetRightMargin(0.15);
    hUncertaintyTotal->Draw("COLZ");

    c1->cd(5);
    gPad->SetRightMargin(0.15);
    hMaxDeviation->Draw("COLZ");

    c1->SaveAs("Plots/modelplots/model_uncertainties_ind.png");

    // Separater Plot für maximale Abweichung
    TCanvas *c3 = new TCanvas("c3", "Maximum Deviation", 900, 800);
    c3->SetRightMargin(0.15);
    hMaxDeviation->SetTitle("Maximum Deviation |#Delta#vec{#alpha}|; m^{2}(K^{-}#pi^{+}) [GeV^{2}]; m^{2}(pK^{-}) [GeV^{2}]");
    hMaxDeviation->Draw("COLZ");

    c3->SaveAs("Plots/modelplots/max_deviation_ind.png");

    // Vektorfeld mit Unsicherheiten
    TCanvas *c2 = new TCanvas("c2", "Uncertainty Vector Field", 900, 800);
    hUncertaintyTotal->Draw("COLZ");

    // Pfeile für Unsicherheitsvektoren zeichnen
    int stride = 6;
    double max_unc = hUncertaintyTotal->GetMaximum();
    double base_arrow_length = 0.15 * (xmax - xmin) / nx;

    for (int i = 1; i <= nx; i += stride)
    {
        for (int j = 1; j <= ny; j += stride)
        {
            double s23 = hUncertaintyTotal->GetXaxis()->GetBinCenter(i);
            double s13 = hUncertaintyTotal->GetYaxis()->GetBinCenter(j);
            double uncX = hUncertaintyX->GetBinContent(i, j);
            double uncZ = hUncertaintyZ->GetBinContent(i, j);
            double uncTotal = hUncertaintyTotal->GetBinContent(i, j);

            if (uncTotal > 1e-4)
            {
                double scale = 50.0;
                double arrow_length = base_arrow_length * scale * (uncTotal / max_unc);
                double dx = arrow_length * uncZ / uncTotal;
                double dy = arrow_length * uncX / uncTotal;

                TArrow *arrow = new TArrow(s23, s13, s23 + dx, s13 + dy, 0.005, "|>");
                arrow->SetLineColor(kBlack);
                arrow->SetLineWidth(1 + (int)(3 * uncTotal / max_unc));
                arrow->Draw();
            }
        }
    }

    hUncertaintyTotal->SetTitle("Model Uncertainty Vector Field (X: #Delta#alpha_{x}/I, Z: #Delta#alpha_{z}/I)");
    c2->SaveAs("Plots/modelplots/model_uncertainty_vectorfield_ind.png");

    // Ergebnisse in ROOT-Datei speichern
    TFile *outFile = new TFile("Root/model_uncertainties_imd.root", "RECREATE");

    outFile->Close();

    std::cout << "Done! Results saved to:" << std::endl;
    std::cout << "  - Plots/modelplots/model_uncertainties.png" << std::endl;
    std::cout << "  - Plots/modelplots/model_uncertainty_vectorfield.png" << std::endl;
    std::cout << "  - Plots/modelplots/max_deviation.png" << std::endl;
    std::cout << "  - Root/model_uncertainties.root" << std::endl;
    std::cout << "Maximum uncertainty (total): " << max_unc << std::endl;
    std::cout << "Maximum deviation from model0: " << hMaxDeviation->GetMaximum() << std::endl;

    refFile->Close();
    delete c1;
    delete c2;
    delete c3;
    delete outFile;
}
