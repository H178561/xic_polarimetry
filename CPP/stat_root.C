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

void stat_root()
{
    gStyle->SetOptStat(0);

    std::cout << "Loading statistical sample histograms..." << std::endl;

    // Referenzmodell (model0) aus Root/ laden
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

    // Histogramme für Standardabweichungen (statistische Unsicherheit)
    TH2D *hStatUncX = new TH2D("hStatUncX",
                               "Statistical Uncertainty #alpha_{x}/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                               nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hStatUncY = new TH2D("hStatUncY",
                               "Statistical Uncertainty #alpha_{y}/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                               nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hStatUncZ = new TH2D("hStatUncZ",
                               "Statistical Uncertainty #alpha_{z}/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                               nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hStatUncTotal = new TH2D("hStatUncTotal",
                                   "Total Statistical Uncertainty |#sigma(#alpha/I)|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    // Histogramme für Standardabweichungen in I*alpha / I
    TH2D *hStatUncIAlphaX = new TH2D("hStatUncIAlphaX",
                                     "#sigma(I#times#alpha_{x})/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                     nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hStatUncIAlphaY = new TH2D("hStatUncIAlphaY",
                                     "#sigma(I#times#alpha_{y})/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                     nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hStatUncIAlphaZ = new TH2D("hStatUncIAlphaZ",
                                     "#sigma(I#times#alpha_{z})/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                     nx, xmin, xmax, ny, ymin, ymax);

    // Histogramme für Standardabweichungen der Alpha-Komponenten (ohne I-Normierung)
    TH2D *hStatUncAlphaX = new TH2D("hStatUncAlphaX",
                                    "#sigma(#alpha_{x}); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                    nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hStatUncAlphaY = new TH2D("hStatUncAlphaY",
                                    "#sigma(#alpha_{y}); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                    nx, xmin, xmax, ny, ymin, ymax);
    TH2D *hStatUncAlphaZ = new TH2D("hStatUncAlphaZ",
                                    "#sigma(#alpha_{z}); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                    nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hStatUncAlphaAbs = new TH2D("hStatUncAlphaAbs",
                                      "#sigma(|#alpha|); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                      nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hStatUncIAlphaAbs = new TH2D("hStatUncIAlphaAbs",
                                       "#sigma(I#times|#alpha|)/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                       nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hStatUncIntensity = new TH2D("hStatUncIntensity",
                                       "#sigma(I); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                       nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hStatUncIntensityPercent = new TH2D("hStatUncIntensityPercent",
                                              "#sigma(I)/I_{max} [%]; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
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

    // Alle statistischen Samples laden (aus Root_stat/)
    int n_samples = 0;
    for (int sample_id = 1; sample_id <= 200; ++sample_id) // Annahme: bis zu 200 Samples
    {
        std::string fileName = "Root_stat/model_sample_" + std::to_string(sample_id) + "_polarimetry_histograms.root";
        TFile *file = TFile::Open(fileName.c_str());

        if (!file || file->IsZombie())
        {
            // Stoppe wenn keine weiteren Samples gefunden werden
            if (sample_id > 10) // Erwarte mindestens 10 Samples
                break;
            continue;
        }

        TH2D *hAlphaX = (TH2D *)file->Get("hAlphaX");
        TH2D *hAlphaY = (TH2D *)file->Get("hAlphaY");
        TH2D *hAlphaZ = (TH2D *)file->Get("hAlphaZ");
        TH2D *hSampleDalitz = (TH2D *)file->Get("dalitz2");

        if (!hAlphaX || !hAlphaY || !hAlphaZ || !hSampleDalitz)
        {
            std::cout << "Warning: Could not load histograms from " << fileName << ", skipping..." << std::endl;
            file->Close();
            continue;
        }

        std::cout << "Loaded sample " << sample_id << std::endl;
        n_samples++;

        // Werte für jedes Bin sammeln
        for (int i = 1; i <= nx; ++i)
        {
            for (int j = 1; j <= ny; ++j)
            {
                double alphaX = hAlphaX->GetBinContent(i, j);
                double alphaY = hAlphaY->GetBinContent(i, j);
                double alphaZ = hAlphaZ->GetBinContent(i, j);
                double intensity = hSampleDalitz->GetBinContent(i, j);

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

    std::cout << "Loaded " << n_samples << " statistical samples" << std::endl;
    std::cout << "Calculating statistical uncertainties..." << std::endl;

    // Statistische Unsicherheiten berechnen: Standardabweichung über alle Samples
    for (int i = 1; i <= nx; ++i)
    {
        for (int j = 1; j <= ny; ++j)
        {
            double refX = hRefAlphaX->GetBinContent(i, j);
            double refY = hRefAlphaY->GetBinContent(i, j);
            double refZ = hRefAlphaZ->GetBinContent(i, j);
            double refIntensity = hDalitz->GetBinContent(i, j);

            std::vector<double> &valsX = alphaX_values[i][j];
            std::vector<double> &valsY = alphaY_values[i][j];
            std::vector<double> &valsZ = alphaZ_values[i][j];
            std::vector<double> &valsI = intensity_values[i][j];

            if (valsX.empty() || refIntensity <= 1e-10 || std::isnan(refIntensity))
            {
                continue;
            }

            int count = valsX.size();

            // Berechne Mittelwerte über alle Samples
            double meanX = 0.0, meanY = 0.0, meanZ = 0.0, meanI = 0.0;
            double meanAlphaAbs = 0.0;
            double meanIAlphaX = 0.0, meanIAlphaY = 0.0, meanIAlphaZ = 0.0, meanIAlphaAbs = 0.0;

            for (int k = 0; k < count; ++k)
            {
                meanX += valsX[k];
                meanY += valsY[k];
                meanZ += valsZ[k];
                meanI += valsI[k];

                double alphaAbs = std::sqrt(valsX[k] * valsX[k] + valsY[k] * valsY[k] + valsZ[k] * valsZ[k]);
                meanAlphaAbs += alphaAbs;

                meanIAlphaX += valsI[k] * valsX[k];
                meanIAlphaY += valsI[k] * valsY[k];
                meanIAlphaZ += valsI[k] * valsZ[k];
                meanIAlphaAbs += valsI[k] * alphaAbs;
            }

            meanX /= count;
            meanY /= count;
            meanZ /= count;
            meanI /= count;
            meanAlphaAbs /= count;
            meanIAlphaX /= count;
            meanIAlphaY /= count;
            meanIAlphaZ /= count;
            meanIAlphaAbs /= count;

            // Berechne Standardabweichungen
            double sumSqDiffX = 0.0, sumSqDiffY = 0.0, sumSqDiffZ = 0.0;
            double sumSqDiffAlphaAbs = 0.0;
            double sumSqDiffIAlphaX = 0.0, sumSqDiffIAlphaY = 0.0, sumSqDiffIAlphaZ = 0.0;
            double sumSqDiffIAlphaAbs = 0.0;
            double sumSqDiffI = 0.0;
            double sumSqDiffNormX = 0.0, sumSqDiffNormY = 0.0, sumSqDiffNormZ = 0.0;

            for (int k = 0; k < count; ++k)
            {
                // Alpha-Komponenten (original, ohne I-Normierung)
                double diffX = valsX[k] - meanX;
                double diffY = valsY[k] - meanY;
                double diffZ = valsZ[k] - meanZ;
                sumSqDiffX += diffX * diffX;
                sumSqDiffY += diffY * diffY;
                sumSqDiffZ += diffZ * diffZ;

                // |alpha|
                double alphaAbs = std::sqrt(valsX[k] * valsX[k] + valsY[k] * valsY[k] + valsZ[k] * valsZ[k]);
                double diffAlphaAbs = alphaAbs - meanAlphaAbs;
                sumSqDiffAlphaAbs += diffAlphaAbs * diffAlphaAbs;

                // I*alpha
                double IAlphaX = valsI[k] * valsX[k];
                double IAlphaY = valsI[k] * valsY[k];
                double IAlphaZ = valsI[k] * valsZ[k];
                double IAlphaAbs = valsI[k] * alphaAbs;

                sumSqDiffIAlphaX += (IAlphaX - meanIAlphaX) * (IAlphaX - meanIAlphaX);
                sumSqDiffIAlphaY += (IAlphaY - meanIAlphaY) * (IAlphaY - meanIAlphaY);
                sumSqDiffIAlphaZ += (IAlphaZ - meanIAlphaZ) * (IAlphaZ - meanIAlphaZ);
                sumSqDiffIAlphaAbs += (IAlphaAbs - meanIAlphaAbs) * (IAlphaAbs - meanIAlphaAbs);

                // Intensität
                double diffI = valsI[k] - meanI;
                sumSqDiffI += diffI * diffI;

                // Normierte Werte (alpha/I)
                double normX = valsX[k] / valsI[k];
                double normY = valsY[k] / valsI[k];
                double normZ = valsZ[k] / valsI[k];
                double refNormX = refX / refIntensity;
                double refNormY = refY / refIntensity;
                double refNormZ = refZ / refIntensity;

                sumSqDiffNormX += (normX - refNormX) * (normX - refNormX);
                sumSqDiffNormY += (normY - refNormY) * (normY - refNormY);
                sumSqDiffNormZ += (normZ - refNormZ) * (normZ - refNormZ);
            }

            // Standardabweichungen berechnen (RMS)
            double statUncX = (count > 1) ? std::sqrt(sumSqDiffX / (count - 1)) : 0.0;
            double statUncY = (count > 1) ? std::sqrt(sumSqDiffY / (count - 1)) : 0.0;
            double statUncZ = (count > 1) ? std::sqrt(sumSqDiffZ / (count - 1)) : 0.0;
            double statUncAlphaAbs = (count > 1) ? std::sqrt(sumSqDiffAlphaAbs / (count - 1)) : 0.0;
            double statUncI = (count > 1) ? std::sqrt(sumSqDiffI / (count - 1)) : 0.0;

            // Für I*alpha / I: Standardabweichung geteilt durch mittlere Intensität
            double statUncIAlphaX = (count > 1) ? std::sqrt(sumSqDiffIAlphaX / (count - 1)) / meanI : 0.0;
            double statUncIAlphaY = (count > 1) ? std::sqrt(sumSqDiffIAlphaY / (count - 1)) / meanI : 0.0;
            double statUncIAlphaZ = (count > 1) ? std::sqrt(sumSqDiffIAlphaZ / (count - 1)) / meanI : 0.0;
            double statUncIAlphaAbs = (count > 1) ? std::sqrt(sumSqDiffIAlphaAbs / (count - 1)) / meanI : 0.0;

            // Für alpha/I: Standardabweichung der normierten Werte
            double statUncNormX = (count > 1) ? std::sqrt(sumSqDiffNormX / (count - 1)) : 0.0;
            double statUncNormY = (count > 1) ? std::sqrt(sumSqDiffNormY / (count - 1)) : 0.0;
            double statUncNormZ = (count > 1) ? std::sqrt(sumSqDiffNormZ / (count - 1)) : 0.0;
            double statUncNormTotal = std::sqrt(statUncNormX * statUncNormX +
                                                statUncNormY * statUncNormY +
                                                statUncNormZ * statUncNormZ);

            // Histogramme füllen
            hStatUncX->SetBinContent(i, j, statUncNormX);
            hStatUncY->SetBinContent(i, j, statUncNormY);
            hStatUncZ->SetBinContent(i, j, statUncNormZ);
            hStatUncTotal->SetBinContent(i, j, statUncNormTotal);

            hStatUncIAlphaX->SetBinContent(i, j, statUncIAlphaX);
            hStatUncIAlphaY->SetBinContent(i, j, statUncIAlphaY);
            hStatUncIAlphaZ->SetBinContent(i, j, statUncIAlphaZ);
            hStatUncIAlphaAbs->SetBinContent(i, j, statUncIAlphaAbs);

            hStatUncAlphaX->SetBinContent(i, j, statUncX);
            hStatUncAlphaY->SetBinContent(i, j, statUncY);
            hStatUncAlphaZ->SetBinContent(i, j, statUncZ);
            hStatUncAlphaAbs->SetBinContent(i, j, statUncAlphaAbs);
            hStatUncIntensity->SetBinContent(i, j, statUncI / refIntensity);
            hStatUncIntensityPercent->SetBinContent(i, j, statUncI / maxintensity);
        }
    }

    std::cout << "Creating plots..." << std::endl;

    // Plots erstellen - 2x3 Grid
    TCanvas *c1 = new TCanvas("c1", "Statistical Uncertainties", 1800, 1200);
    c1->Divide(3, 2);

    c1->cd(1);
    gPad->SetRightMargin(0.15);
    hStatUncX->Draw("COLZ");

    c1->cd(2);
    gPad->SetRightMargin(0.15);
    hStatUncY->Draw("COLZ");

    c1->cd(3);
    gPad->SetRightMargin(0.15);
    hStatUncZ->Draw("COLZ");

    c1->cd(4);
    gPad->SetRightMargin(0.15);
    hStatUncIAlphaX->Draw("COLZ");

    c1->cd(5);
    gPad->SetRightMargin(0.15);
    hStatUncIAlphaY->Draw("COLZ");

    c1->cd(6);
    gPad->SetRightMargin(0.15);
    hStatUncIAlphaZ->Draw("COLZ");

    c1->SaveAs("Plots/stat_uncertainty/stat_uncertainties.png");

    // Canvas für I*alpha Unsicherheiten
    TCanvas *c4 = new TCanvas("c4", "I*Alpha Statistical Uncertainties", 2400, 800);
    c4->Divide(3, 1);

    c4->cd(1);
    gPad->SetRightMargin(0.15);
    hStatUncIAlphaX->SetTitle("#sigma(I#times#alpha_{x})/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]");
    hStatUncIAlphaX->SetMaximum(0.15);
    hStatUncIAlphaX->SetTitle("");
    hStatUncIAlphaX->Draw("COLZ");

    c4->cd(2);
    gPad->SetRightMargin(0.15);
    hStatUncIAlphaY->SetTitle("#sigma(I#times#alpha_{y})/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]");
    hStatUncIAlphaY->SetMaximum(0.15);
    hStatUncIAlphaY->SetTitle("");
    hStatUncIAlphaY->Draw("COLZ");

    c4->cd(3);
    gPad->SetRightMargin(0.15);
    hStatUncIAlphaZ->SetTitle("#sigma(I#times#alpha_{z})/I; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]");
    hStatUncIAlphaZ->SetMaximum(0.15);
    hStatUncIAlphaZ->SetTitle("");
    hStatUncIAlphaZ->Draw("COLZ");

    c4->SaveAs("Plots/stat_uncertainty/stat_Ialpha_uncertainties.png");

    // Canvas für Alpha-Komponenten Unsicherheiten (ohne I)
    TCanvas *c7 = new TCanvas("c7", "Alpha Component Statistical Uncertainties", 2400, 800);
    c7->Divide(3, 1);
    // maximum from hStatUncAlphaAbs
    double maximum = hStatUncAlphaAbs->GetMaximum();

    c7->cd(1);
    gPad->SetRightMargin(0.15);
    hStatUncAlphaX->SetTitle("#sigma(#alpha_{x}); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]");
    hStatUncAlphaX->SetMaximum(maximum);
    hStatUncAlphaX->SetTitle("");
    hStatUncAlphaX->Draw("COLZ");

    c7->cd(2);
    gPad->SetRightMargin(0.15);
    hStatUncAlphaY->SetTitle("#sigma(#alpha_{y}); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]");
    hStatUncAlphaY->SetMaximum(maximum);
    hStatUncAlphaY->SetTitle("");
    hStatUncAlphaY->Draw("COLZ");

    c7->cd(3);
    gPad->SetRightMargin(0.15);
    hStatUncAlphaZ->SetTitle("#sigma(#alpha_{z}); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]");
    hStatUncAlphaZ->SetMaximum(maximum);
    hStatUncAlphaZ->SetTitle("");
    hStatUncAlphaZ->Draw("COLZ");

    c7->SaveAs("Plots/stat_uncertainty/stat_alpha_component_uncertainties.png");

    // Canvas für |alpha| Unsicherheit
    TCanvas *c6 = new TCanvas("c6", "Alpha Absolute Statistical Uncertainty", 800, 800);
    c6->SetRightMargin(0.15);
    hStatUncAlphaAbs->SetTitle("#sigma(|#alpha|); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]");
    hStatUncAlphaAbs->SetMaximum(maximum);
    hStatUncAlphaAbs->SetTitle("");
    hStatUncAlphaAbs->Draw("COLZ");
    c6->SaveAs("Plots/stat_uncertainty/stat_alphaAbs_uncertainty.png");

    // Canvas für I*|alpha| Unsicherheit
    TCanvas *c5 = new TCanvas("c5", "I*|Alpha| Statistical Uncertainty", 800, 800);
    c5->SetRightMargin(0.15);
    hStatUncIAlphaAbs->SetTitle("#sigma(I#times|#alpha|)/I; m^{2}(K^{-}#pi^{+}) [GeV^{2}]; m^{2}(pK^{-}) [GeV^{2}]");
    hStatUncIAlphaAbs->SetMaximum(0.15);
    hStatUncIAlphaAbs->SetTitle("");
    hStatUncIAlphaAbs->Draw("COLZ");
    c5->SaveAs("Plots/stat_uncertainty/stat_IalphaAbs_uncertainty.png");

    // Canvas für Intensitäts-Unsicherheit
    TCanvas *c8 = new TCanvas("c8", "Intensity Statistical Uncertainty", 800, 800);
    c8->SetRightMargin(0.15);
    hStatUncIntensity->SetTitle("");
    hStatUncIntensity->Draw("COLZ");
    c8->SaveAs("Plots/stat_uncertainty/stat_intensity_uncertainty.png");

    // Intensität statistische Unsicherheit in Prozent
    TCanvas *c9 = new TCanvas("c9", "Intensity Statistical Uncertainty (%)", 800, 800);
    c9->SetRightMargin(0.15);
    hStatUncIntensityPercent->SetTitle("");
    hStatUncIntensityPercent->Draw("COLZ");
    c9->SaveAs("Plots/stat_uncertainty/stat_intensity_uncertainty_percent.png");

    // Vektorfeld mit statistischen Unsicherheiten
    TCanvas *c2 = new TCanvas("c2", "Statistical Uncertainty Vector Field", 800, 800);
    c2->SetRightMargin(0.15);
    hStatUncTotal->Draw("COLZ");

    // Pfeile für Unsicherheitsvektoren zeichnen
    int stride = 6;
    double max_unc = hStatUncTotal->GetMaximum();
    double base_arrow_length = 0.15 * (xmax - xmin) / nx;

    for (int i = 1; i <= nx; i += stride)
    {
        for (int j = 1; j <= ny; j += stride)
        {
            double s23 = hStatUncTotal->GetXaxis()->GetBinCenter(i);
            double s13 = hStatUncTotal->GetYaxis()->GetBinCenter(j);
            double uncX = hStatUncX->GetBinContent(i, j);
            double uncZ = hStatUncZ->GetBinContent(i, j);
            double uncTotal = hStatUncTotal->GetBinContent(i, j);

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

    hStatUncTotal->SetTitle("Statistical Uncertainty Vector Field (X: #sigma(#alpha_{x}/I), Z: #sigma(#alpha_{z}/I))");
    c2->SaveAs("Plots/stat_uncertainty/stat_uncertainty_vectorfield.png");

    // Ergebnisse in ROOT-Datei speichern
    TFile *outFile = new TFile("Root_stat/stat_uncertainties.root", "RECREATE");
    hStatUncX->Write();
    hStatUncY->Write();
    hStatUncZ->Write();
    hStatUncTotal->Write();
    hStatUncIAlphaX->Write();
    hStatUncIAlphaY->Write();
    hStatUncIAlphaZ->Write();
    hStatUncIAlphaAbs->Write();
    hStatUncAlphaX->Write();
    hStatUncAlphaY->Write();
    hStatUncAlphaZ->Write();
    hStatUncAlphaAbs->Write();
    hStatUncIntensity->Write();
    outFile->Close();

    std::cout << "\nDone! Results saved to:" << std::endl;
    std::cout << "  - Plots/stat_uncertainty/stat_uncertainties.png" << std::endl;
    std::cout << "  - Plots/stat_uncertainty/stat_Ialpha_uncertainties.png" << std::endl;
    std::cout << "  - Plots/stat_uncertainty/stat_alpha_component_uncertainties.png" << std::endl;
    std::cout << "  - Plots/stat_uncertainty/stat_alphaAbs_uncertainty.png" << std::endl;
    std::cout << "  - Plots/stat_uncertainty/stat_IalphaAbs_uncertainty.png" << std::endl;
    std::cout << "  - Plots/stat_uncertainty/stat_intensity_uncertainty.png" << std::endl;
    std::cout << "  - Plots/stat_uncertainty/stat_uncertainty_vectorfield.png" << std::endl;
    std::cout << "  - Root_stat/stat_uncertainties.root" << std::endl;
    std::cout << "\nMaximum statistical uncertainty (total): " << max_unc << std::endl;
    std::cout << "Number of samples used: " << n_samples << std::endl;

    refFile->Close();
    delete c1;
    delete c2;
    delete c4;
    delete c5;
    delete c6;
    delete c7;
    delete c8;
    delete outFile;
}
