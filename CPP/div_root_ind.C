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

void div_root_ind(bool savePlots = false)
{
    gStyle->SetOptStat(0);

    if (savePlots)
    {
        std::cout << "Plot saving enabled - plots will be saved to Plots/modelplots/" << std::endl;
    }
    else
    {
        std::cout << "Plot saving disabled - use div_root_ind(true) to save plots" << std::endl;
    }

    // Liste aller verfügbaren Modelle
    std::vector<std::string> models = {
        "model0",
        "model1",
        "model2",
        "model3", "model4", "model5",
        "model6", "model7", "model8", "model9", "model10", "model11",
        "model12", "model13", "model14", "model15", "model16", "model17",
        "model18", "model19", "model20", "model21", "model22", "model23", "model24",
        "model25", "model26",
        "model27", "model28", "model29",
        "model30",
        "model31"};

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
    double maxintensity = hDalitz->GetMaximum();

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

    // Histogramme für maximale Abweichungen in I*alpha / I
    TH2D *hMaxDevIAlphaX = new TH2D("hMaxDevIAlphaX",
                                    "Max |#Delta(I#times#alpha_{x})|/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                    nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hMaxDevIAlphaY = new TH2D("hMaxDevIAlphaY",
                                    "Max |#Delta(I#times#alpha_{y})|/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                    nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hMaxDevIAlphaZ = new TH2D("hMaxDevIAlphaZ",
                                    "Max |#Delta(I#times#alpha_{z})|/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                    nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hMaxDevAlphaAbs = new TH2D("hMaxDevAlphaAbs",
                                     "Max |#Delta|#alpha||; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                     nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hMaxDevAlphaAbsTest = new TH2D("hMaxDevAlphaAbsTest",
                                         "Max |#Delta|#alpha||; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                         nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hMaxDevAlphaX = new TH2D("hMaxDevAlphaX",
                                   "Max |#Delta#alpha_{x}|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hMaxDevAlphaY = new TH2D("hMaxDevAlphaY",
                                   "Max |#Delta#alpha_{y}|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hMaxDevAlphaZ = new TH2D("hMaxDevAlphaZ",
                                   "Max |#Delta#alpha_{z}|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hMaxDecIAlphaAbs = new TH2D("hMaxDecIAlphaAbs",
                                      "Max |#Delta(I#times|#alpha|)|/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                      nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hMaxDevIntensity = new TH2D("hMaxDevIntensity",
                                      "Max |#DeltaI|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                      nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hMaxDevIntensityNorm = new TH2D("hMaxDevIntensityNorm",
                                          "Max |#DeltaI|/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                          nx, xmin, xmax, ny, ymin, ymax);

    // Vektoren zum Speichern der Werte für jedes Bin
    std::vector<std::vector<std::vector<double>>> alphaX_values(nx + 1,
                                                                std::vector<std::vector<double>>(ny + 1));
    std::vector<std::vector<std::vector<double>>> alphaY_values(nx + 1,
                                                                std::vector<std::vector<double>>(ny + 1));
    std::vector<std::vector<std::vector<double>>> alphaZ_values(nx + 1,
                                                                std::vector<std::vector<double>>(ny + 1));
    std::vector<std::vector<std::vector<double>>> intensity_values(nx + 1,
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

        // Erstelle |alpha| Histogramm für dieses Modell
        TH2D *hAlphaAbs = new TH2D(("hAlphaAbs_" + modelName).c_str(),
                                   ("|#vec{#alpha}| - " + modelName + "; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]").c_str(),
                                   nx, xmin, xmax, ny, ymin, ymax);

        for (int i = 1; i <= nx; ++i)
        {
            for (int j = 1; j <= ny; ++j)
            {
                double alphaX = hAlphaX->GetBinContent(i, j);
                double alphaY = hAlphaY->GetBinContent(i, j);
                double alphaZ = hAlphaZ->GetBinContent(i, j);

                if (!std::isnan(alphaX) && !std::isnan(alphaY) && !std::isnan(alphaZ))
                {
                    double alphaAbs = std::sqrt(alphaX * alphaX + alphaY * alphaY + alphaZ * alphaZ);
                    hAlphaAbs->SetBinContent(i, j, alphaAbs);
                }
            }
        }

        // Speichere |alpha| Histogramm
        TCanvas *cAlphaAbs = new TCanvas(("c_" + modelName).c_str(), ("|alpha| - " + modelName).c_str(), 800, 800);
        cAlphaAbs->SetRightMargin(0.15);
        hAlphaAbs->SetMinimum(0.0);
        hAlphaAbs->SetMaximum(1.0);
        hAlphaAbs->Draw("COLZ");
        std::string plotFileName = "Plots/modelplots/alphaabs_models/alphaabs_" + modelName + ".png";
<<<<<<< Updated upstream
        if (savePlots)
        {
            cAlphaAbs->SaveAs(plotFileName.c_str());
            std::cout << "Saved: " << plotFileName << std::endl;
        }
=======
        cAlphaAbs->SaveAs(plotFileName.c_str());
>>>>>>> Stashed changes
        delete cAlphaAbs;
        delete hAlphaAbs;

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

                // Nur physikalische Werte speichern (nicht NaN, nicht 0)
                if (!std::isnan(alphaX) && !std::isnan(alphaY) && !std::isnan(alphaZ) &&
                    !std::isnan(intensity) && intensity > 0)
                {
                    alphaX_values[i][j].push_back(alphaX);
                    alphaY_values[i][j].push_back(alphaY);
                    alphaZ_values[i][j].push_back(alphaZ);
                    intensity_values[i][j].push_back(intensity);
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
            double alphaabsvalue = std::sqrt(refX * refX + refY * refY + refZ * refZ);
            ;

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

            double refAlphaAbs = alphaabsvalue;
            std::vector<double> &valsX = alphaX_values[i][j];
            std::vector<double> &valsY = alphaY_values[i][j];
            std::vector<double> &valsZ = alphaZ_values[i][j];
            std::vector<double> &valsI = intensity_values[i][j];

            if (valsX.empty() || std::isnan(refX) || std::isnan(refY) || std::isnan(refZ))
            {
                continue;
            }

            // Berechne I*alpha für Referenzmodell
            double refIAlphaX = refIntensity * refX;
            double refIAlphaY = refIntensity * refY;
            double refIAlphaZ = refIntensity * refZ;
            double refIAlphaAbs = refIntensity * refAlphaAbs;

            // Speichere Original-Referenzwerte (nicht normiert) für Alpha-Komponenten-Vergleich
            double refAlphaX_orig = hRefAlphaX->GetBinContent(i, j);
            double refAlphaY_orig = hRefAlphaY->GetBinContent(i, j);
            double refAlphaZ_orig = hRefAlphaZ->GetBinContent(i, j);

            // Normiere Referenzwerte durch Intensität für α/I Unsicherheiten
            refX /= refIntensity;
            refY /= refIntensity;
            refZ /= refIntensity;

            // Berechne quadratische Abweichungen vom Referenzmodell
            double sumSqDiffX = 0.0;
            double sumSqDiffY = 0.0;
            double sumSqDiffZ = 0.0;
            double maxDeviationTotal = 0.0;
            double maxDevIAlphaX = 0.0;
            double maxDevIAlphaY = 0.0;
            double maxDevIAlphaZ = 0.0;
            double maxDevAlphaAbs = 0.0;
            double maxDecIAlphaAbs = 0.0;
            double maxDevAlphaX_comp = 0.0;
            double maxDevAlphaY_comp = 0.0;
            double maxDevAlphaZ_comp = 0.0;
            double maxDevIntensity = 0.0;
            int count = valsX.size();

            for (int k = 0; k < count; ++k)
            {
                // Normierte Werte für α/I Unsicherheiten
                double normX = valsX[k] / valsI[k];
                double normY = valsY[k] / valsI[k];
                double normZ = valsZ[k] / valsI[k];

                double diffX = normX - refX;
                double diffY = normY - refY;
                double diffZ = normZ - refZ;
                sumSqDiffX += diffX * diffX;
                sumSqDiffY += diffY * diffY;
                sumSqDiffZ += diffZ * diffZ;

                // Berechne |Δα/I| für dieses Modell
                double deviationTotal = std::sqrt(diffX * diffX + diffY * diffY + diffZ * diffZ);
                if (deviationTotal > maxDeviationTotal)
                {
                    maxDeviationTotal = deviationTotal;
                }

                // Berechne I*alpha Abweichungen / I (= Abweichungen in α gewichtet mit mittlerer Intensität)
                double IAlphaX = valsI[k] * valsX[k];
                double IAlphaY = valsI[k] * valsY[k];
                double IAlphaZ = valsI[k] * valsZ[k];

                // double devIAlphaX = std::abs(IAlphaX - refIAlphaX) / refIntensity;
                // double devIAlphaY = std::abs(IAlphaY - refIAlphaY) / refIntensity;
                // double devIAlphaZ = std::abs(IAlphaZ - refIAlphaZ) / refIntensity;

                double devIAlphaX = std::abs(IAlphaX - refIAlphaX);
                double devIAlphaY = std::abs(IAlphaY - refIAlphaY);
                double devIAlphaZ = std::abs(IAlphaZ - refIAlphaZ);

                if (devIAlphaX > maxDevIAlphaX)
                    maxDevIAlphaX = devIAlphaX / refIntensity;
                if (devIAlphaY > maxDevIAlphaY)
                    maxDevIAlphaY = devIAlphaY / refIntensity;
                if (devIAlphaZ > maxDevIAlphaZ)
                    maxDevIAlphaZ = devIAlphaZ / refIntensity;

                // Für |alpha|: Abweichung ohne I
                double alphaAbs = std::sqrt(valsX[k] * valsX[k] + valsY[k] * valsY[k] + valsZ[k] * valsZ[k]);
                // double alphaAbs = std::sqrt(refAlphaX_orig * refAlphaX_orig + refAlphaY_orig * refAlphaY_orig + refAlphaZ_orig * refAlphaZ_orig);

                double devAlphaAbs = std::abs(alphaAbs - refAlphaAbs);
                // << k << " " << alphaAbs << " " << refAlphaAbs << " " << devAlphaAbs << " " << maxDevAlphaAbs << std::endl;

                if (devAlphaAbs > maxDevAlphaAbs)
                {
                    maxDevAlphaAbs = devAlphaAbs;
                }

                // Für I*|alpha|: Abweichung in I*|alpha| geteilt durch I
                double IAlphaAbs = valsI[k] * alphaAbs;
                double devIAlphaAbs = std::abs(IAlphaAbs - refIAlphaAbs);
                if (devIAlphaAbs > maxDecIAlphaAbs)
                    maxDecIAlphaAbs = devIAlphaAbs / refIntensity;

                // Für Alpha-Komponenten einzeln: direkte Abweichung der ursprünglichen Alpha-Werte (ohne I-Normierung)
                double devAlphaX_comp = std::abs(valsX[k] - refAlphaX_orig);
                double devAlphaY_comp = std::abs(valsY[k] - refAlphaY_orig);
                double devAlphaZ_comp = std::abs(valsZ[k] - refAlphaZ_orig);
                if (devAlphaX_comp > maxDevAlphaX_comp)
                    maxDevAlphaX_comp = devAlphaX_comp;
                if (devAlphaY_comp > maxDevAlphaY_comp)
                    maxDevAlphaY_comp = devAlphaY_comp;
                if (devAlphaZ_comp > maxDevAlphaZ_comp)
                    maxDevAlphaZ_comp = devAlphaZ_comp;

                // Für Intensität: Abweichung der Dalitz-Intensität
                double devIntensity = std::abs(valsI[k] - refIntensity);
                if (devIntensity > maxDevIntensity)
                    maxDevIntensity = devIntensity;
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
            hMaxDevIAlphaX->SetBinContent(i, j, maxDevIAlphaX);
            hMaxDevIAlphaY->SetBinContent(i, j, maxDevIAlphaY);
            hMaxDevIAlphaZ->SetBinContent(i, j, maxDevIAlphaZ);
            hMaxDevAlphaAbs->SetBinContent(i, j, maxDevAlphaAbs);
            hMaxDecIAlphaAbs->SetBinContent(i, j, maxDecIAlphaAbs);
            hMaxDevAlphaX->SetBinContent(i, j, maxDevAlphaX_comp);
            hMaxDevAlphaY->SetBinContent(i, j, maxDevAlphaY_comp);
            hMaxDevAlphaZ->SetBinContent(i, j, maxDevAlphaZ_comp);
            hMaxDevIntensity->SetBinContent(i, j, maxDevIntensity / maxintensity);
            hMaxDevIntensityNorm->SetBinContent(i, j, maxDevIntensity / refIntensity);
            hMaxDevAlphaAbsTest->SetBinContent(i, j, refAlphaAbs);
        }
    }

    std::cout << "Creating plots..." << std::endl;

    // Plots erstellen - erweitert auf 2x3 Grid
    TCanvas *c1 = new TCanvas("c1", "Model Uncertainties", 1800, 1200);
    c1->Divide(3, 2);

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
    hMaxDevIAlphaX->Draw("COLZ");

    c1->cd(5);
    gPad->SetRightMargin(0.15);
    hMaxDevIAlphaY->Draw("COLZ");

    c1->cd(6);
    gPad->SetRightMargin(0.15);
    hMaxDevIAlphaZ->Draw("COLZ");

<<<<<<< Updated upstream
    if (savePlots)
    {
        c1->SaveAs("Plots/modelplots/model_uncertainties_ind.png");
        std::cout << "Saved: Plots/modelplots/model_uncertainties_ind.png" << std::endl;
    }
=======
    // c1->SaveAs("Plots/modelplots/model_uncertainties_ind.png");
>>>>>>> Stashed changes

    // Canvas für I*alpha Abweichungen
    TCanvas *c4 = new TCanvas("c4", "I*Alpha Deviations", 2400, 800);
    c4->Divide(3, 1);
    c4->cd(1);
    gPad->SetRightMargin(0.15);
    hMaxDevIAlphaX->SetMaximum(1.0);
    hMaxDevIAlphaX->SetTitle("");
    hMaxDevIAlphaX->Draw("COLZ");

    c4->cd(2);
    gPad->SetRightMargin(0.15);
    hMaxDevIAlphaY->SetMaximum(1.0);
    hMaxDevIAlphaY->SetTitle("");
    hMaxDevIAlphaY->Draw("COLZ");

    c4->cd(3);
    gPad->SetRightMargin(0.15);
    hMaxDevIAlphaZ->SetMaximum(1.0);
    hMaxDevIAlphaZ->SetTitle("");
    hMaxDevIAlphaZ->Draw("COLZ");

<<<<<<< Updated upstream
    if (savePlots)
    {
        c4->SaveAs("Plots/modelplots/model_Ialpha_deviations_ind.png");
        std::cout << "Saved: Plots/modelplots/model_Ialpha_deviations_ind.png" << std::endl;
    }
=======
    // c4->SaveAs("Plots/modelplots/model_Ialpha_deviations_ind.png");
>>>>>>> Stashed changes

    // Canvas für maximale Abweichungen der Alpha-Komponenten (ohne I)
    TCanvas *c7 = new TCanvas("c7", "Max Alpha Component Deviations", 2400, 800);
    c7->Divide(3, 1);

    c7->cd(1);
    gPad->SetRightMargin(0.15);
    hMaxDevAlphaX->SetTitle("");
    hMaxDevAlphaX->SetMinimum(0.0);
    hMaxDevAlphaX->SetMaximum(1.6);
    hMaxDevAlphaX->Draw("COLZ");

    c7->cd(2);
    gPad->SetRightMargin(0.15);
    hMaxDevAlphaY->SetTitle("");
    hMaxDevAlphaY->SetMinimum(0.0);
    hMaxDevAlphaY->SetMaximum(1.6);
    hMaxDevAlphaY->Draw("COLZ");

    c7->cd(3);
    gPad->SetRightMargin(0.15);
    hMaxDevAlphaZ->SetTitle("");
    hMaxDevAlphaZ->SetMinimum(0.0);
    hMaxDevAlphaZ->SetMaximum(1.6);
    hMaxDevAlphaZ->Draw("COLZ");

<<<<<<< Updated upstream
    if (savePlots)
    {
        c7->SaveAs("Plots/modelplots/model_alpha_component_deviations.png");
        std::cout << "Saved: Plots/modelplots/model_alpha_component_deviations.png" << std::endl;
    }
=======
    // c7->SaveAs("Plots/modelplots/model_alpha_component_deviations.png");
>>>>>>> Stashed changes

    // Canvas für maximale Intensitäts-Abweichung
    TCanvas *c8 = new TCanvas("c8", "Max Intensity Deviation", 800, 800);
    c8->SetRightMargin(0.15);
    hMaxDevIntensity->SetTitle("");
    hMaxDevIntensity->SetMaximum(1.0);
    hMaxDevIntensity->Draw("COLZ");
<<<<<<< Updated upstream
    
    if (savePlots)
    {
        c8->SaveAs("Plots/modelplots/model_intensity_deviation.png");
        std::cout << "Saved: Plots/modelplots/model_intensity_deviation.png" << std::endl;
    }
=======
    // c8->SaveAs("Plots/modelplots/model_intensity_deviation.png");
>>>>>>> Stashed changes

    // Intensität Abweichung normiert auf Bin-Intensität
    TCanvas *c9 = new TCanvas("c9", "Max Intensity Deviation Normalized", 800, 800);
    c9->SetRightMargin(0.15);
    hMaxDevIntensityNorm->SetTitle("");
    hMaxDevIntensityNorm->Draw("COLZ");
<<<<<<< Updated upstream
    
    if (savePlots)
    {
        c9->SaveAs("Plots/modelplots/model_intensity_deviation_normalized.png");
        std::cout << "Saved: Plots/modelplots/model_intensity_deviation_normalized.png" << std::endl;
    }
=======
    // c9->SaveAs("Plots/modelplots/model_intensity_deviation_normalized.png");
>>>>>>> Stashed changes

    TCanvas *c6 = new TCanvas("c6", "Alpha Absolute Deviations", 800, 800);
    c6->SetRightMargin(0.15);
    hMaxDevAlphaAbs->SetTitle("");
    hMaxDevAlphaAbs->Draw("COLZ");
<<<<<<< Updated upstream
    
    if (savePlots)
    {
        c6->SaveAs("Plots/modelplots/model_alphaAbs_deviation_ind.png");
        std::cout << "Saved: Plots/modelplots/model_alphaAbs_deviation_ind.png" << std::endl;
    }
=======
    c6->SaveAs("Plots/modelplots/model_alphaAbs_deviation_ind.png");
>>>>>>> Stashed changes

    TCanvas *c11 = new TCanvas("c11", "model0 alpha test", 800, 800);
    c11->SetRightMargin(0.15);
    hMaxDevAlphaAbsTest->SetTitle("");
    hMaxDevAlphaAbsTest->Draw("COLZ");
<<<<<<< Updated upstream
    
    if (savePlots)
    {
        c11->SaveAs("Plots/modelplots/model_alphaAbs_test.png");
        std::cout << "Saved: Plots/modelplots/model_alphaAbs_test.png" << std::endl;
    }
    
=======
    c11->SaveAs("Plots/modelplots/model_alphaAbs_test.png");
>>>>>>> Stashed changes
    //  Canvas für I*|alpha| Abweichung
    TCanvas *c5 = new TCanvas("c5", "I*|Alpha| Deviation", 800, 800);
    c5->SetRightMargin(0.15);
    hMaxDecIAlphaAbs->SetTitle("");
    hMaxDecIAlphaAbs->SetMaximum(1.0);
    hMaxDecIAlphaAbs->Draw("COLZ");
<<<<<<< Updated upstream
    
    if (savePlots)
    {
        c5->SaveAs("Plots/modelplots/model_IalphaAbs_deviation_ind.png");
        std::cout << "Saved: Plots/modelplots/model_IalphaAbs_deviation_ind.png" << std::endl;
    }
=======
    // c5->SaveAs("Plots/modelplots/model_IalphaAbs_deviation_ind.png");
>>>>>>> Stashed changes

    // Separater Plot für maximale Abweichung
    TCanvas *c3 = new TCanvas("c3", "Maximum Deviation", 800, 800);
    c3->SetRightMargin(0.15);
    hMaxDeviation->SetTitle("Maximum Deviation |#Delta#vec{#alpha}|; m^{2}(K^{-}#pi^{+}) [GeV^{2}]; m^{2}(pK^{-}) [GeV^{2}]");
    hMaxDeviation->Draw("COLZ");

<<<<<<< Updated upstream
    if (savePlots)
    {
        c3->SaveAs("Plots/modelplots/max_deviation_ind.png");
        std::cout << "Saved: Plots/modelplots/max_deviation_ind.png" << std::endl;
    }
=======
    // c3->SaveAs("Plots/modelplots/max_deviation_ind.png");
>>>>>>> Stashed changes

    // Vektorfeld mit Unsicherheiten
    TCanvas *c2 = new TCanvas("c2", "Uncertainty Vector Field", 800, 800);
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
    // c2->SaveAs("Plots/modelplots/model_uncertainty_vectorfield_ind.png");

    // Ergebnisse in ROOT-Datei speichern
    // TFile *outFile = new TFile("Root/model_uncertainties_imd.root", "RECREATE");

    // outFile->Close();

    std::cout << "Done! Results saved to:" << std::endl;
    std::cout << "  - Plots/modelplots/model_uncertainties_ind.png" << std::endl;
    std::cout << "  - Plots/modelplots/model_Ialpha_deviations_ind.png" << std::endl;
    std::cout << "  - Plots/modelplots/model_alpha_component_deviations.png" << std::endl;
    std::cout << "  - Plots/modelplots/model_intensity_deviation.png" << std::endl;
    std::cout << "  - Plots/modelplots/model_IalphaAbs_deviation_ind.png" << std::endl;
    std::cout << "  - Plots/modelplots/model_uncertainty_vectorfield_ind.png" << std::endl;
    std::cout << "  - Plots/modelplots/max_deviation_ind.png" << std::endl;
    std::cout << "  - Root/model_uncertainties_ind.root" << std::endl;
    std::cout << "Maximum uncertainty (total): " << max_unc << std::endl;
    std::cout << "Maximum deviation from model0: " << hMaxDeviation->GetMaximum() << std::endl;
    std::cout << "Maximum I*|alpha| deviation/I: " << hMaxDecIAlphaAbs->GetMaximum() << std::endl;
    std::cout << "Maximum intensity deviation: " << hMaxDevIntensity->GetMaximum() << std::endl;

    refFile->Close();
    delete c1;
    delete c2;
    delete c3;
    delete c4;
    delete c5;
    delete c6;
    delete c7;
    delete c8;
<<<<<<< Updated upstream
    delete c11;
    delete c9;
=======
>>>>>>> Stashed changes
    // delete outFile;
}
