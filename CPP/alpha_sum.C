#include "TFile.h"
#include "TH2D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TArrow.h"
#include "TLatex.h"
#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>

void alpha_sum()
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

    if (!hRefAlphaX || !hRefAlphaY || !hRefAlphaZ)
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

    // Histogramme für Standardabweichungen
    TH2D *hUncertaintyX = new TH2D("hUncertaintyX",
                                   "Model Uncertainty #alpha_{x}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hUncertaintyZ = new TH2D("hUncertaintyZ",
                                   "Model Uncertainty #alpha_{z}; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                   nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hUncertaintyTotal = new TH2D("hUncertaintyTotal",
                                       "Total Model Uncertainty |#Delta#alpha|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                       nx, xmin, xmax, ny, ymin, ymax);

    TH2D *hMaxDeviation = new TH2D("hMaxDeviation",
                                   "Maximum Deviation from model0; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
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

        // Werte für jedes Bin sammeln
        for (int i = 1; i <= nx; ++i)
        {
            for (int j = 1; j <= ny; ++j)
            {
                double alphaX = hAlphaX->GetBinContent(i, j);
                double alphaY = hAlphaY->GetBinContent(i, j);
                double alphaZ = hAlphaZ->GetBinContent(i, j);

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
            hUncertaintyZ->SetBinContent(i, j, uncZ);
            hUncertaintyTotal->SetBinContent(i, j, uncTotal);
            hMaxDeviation->SetBinContent(i, j, maxDeviationTotal);
        }
    }

    std::cout << "Calculating statistical uncertainties from bootstrap samples..." << std::endl;

    // Berechne statistische Unsicherheiten für model0 aus Bootstrap-Samples
    double stat_unc_ax = 0.0;
    double stat_unc_ay = 0.0;
    double stat_unc_az = 0.0;
    double stat_unc_alpha_norm = 0.0;
    
    std::vector<double> bootstrap_ax_values;
    std::vector<double> bootstrap_ay_values;
    std::vector<double> bootstrap_az_values;
    std::vector<double> bootstrap_alpha_norm_values;
    
    // Lade alle Bootstrap-Samples
    for (int sample_idx = 1; sample_idx <= 59; ++sample_idx)
    {
        std::string statFileName = "Root_stat/model_sample_" + std::to_string(sample_idx) + "_polarimetry_histograms.root";
        TFile *statFile = TFile::Open(statFileName.c_str());
        
        if (!statFile || statFile->IsZombie())
        {
            continue;
        }
        
        TH2D *hStatAlphaX = (TH2D *)statFile->Get("hAlphaX");
        TH2D *hStatAlphaY = (TH2D *)statFile->Get("hAlphaY");
        TH2D *hStatAlphaZ = (TH2D *)statFile->Get("hAlphaZ");
        
        if (!hStatAlphaX || !hStatAlphaY || !hStatAlphaZ)
        {
            statFile->Close();
            continue;
        }
        
        // Berechne gewichteten Durchschnitt für dieses Bootstrap-Sample
        double weighted_ax = 0.0;
        double weighted_ay = 0.0;
        double weighted_az = 0.0;
        double weighted_alpha_sq = 0.0;
        double total_weight = 0.0;
        
        for (int i = 1; i <= nx; ++i)
        {
            for (int j = 1; j <= ny; ++j)
            {
                double ax = hStatAlphaX->GetBinContent(i, j);
                double ay = hStatAlphaY->GetBinContent(i, j);
                double az = hStatAlphaZ->GetBinContent(i, j);
                
                double alpha_norm_sq = ax * ax + ay * ay + az * az;
                double weight = std::sqrt(alpha_norm_sq);
                
                if (!std::isnan(ax) && !std::isnan(ay) && !std::isnan(az) && weight > 0)
                {
                    weighted_ax += ax * weight;
                    weighted_ay += ay * weight;
                    weighted_az += az * weight;
                    weighted_alpha_sq += alpha_norm_sq * weight;
                    total_weight += weight;
                }
            }
        }
        
        if (total_weight > 0)
        {
            bootstrap_ax_values.push_back(weighted_ax / total_weight);
            bootstrap_ay_values.push_back(weighted_ay / total_weight);
            bootstrap_az_values.push_back(weighted_az / total_weight);
            bootstrap_alpha_norm_values.push_back(std::sqrt(weighted_alpha_sq / total_weight));
        }
        
        statFile->Close();
    }
    
    // Berechne Standardabweichung der Bootstrap-Verteilung
    if (bootstrap_ax_values.size() > 1)
    {
        double mean_ax = 0.0, mean_ay = 0.0, mean_az = 0.0, mean_norm = 0.0;
        int n_samples = bootstrap_ax_values.size();
        
        for (int k = 0; k < n_samples; ++k)
        {
            mean_ax += bootstrap_ax_values[k];
            mean_ay += bootstrap_ay_values[k];
            mean_az += bootstrap_az_values[k];
            mean_norm += bootstrap_alpha_norm_values[k];
        }
        mean_ax /= n_samples;
        mean_ay /= n_samples;
        mean_az /= n_samples;
        mean_norm /= n_samples;
        
        double sum_sq_ax = 0.0, sum_sq_ay = 0.0, sum_sq_az = 0.0, sum_sq_norm = 0.0;
        for (int k = 0; k < n_samples; ++k)
        {
            sum_sq_ax += (bootstrap_ax_values[k] - mean_ax) * (bootstrap_ax_values[k] - mean_ax);
            sum_sq_ay += (bootstrap_ay_values[k] - mean_ay) * (bootstrap_ay_values[k] - mean_ay);
            sum_sq_az += (bootstrap_az_values[k] - mean_az) * (bootstrap_az_values[k] - mean_az);
            sum_sq_norm += (bootstrap_alpha_norm_values[k] - mean_norm) * (bootstrap_alpha_norm_values[k] - mean_norm);
        }
        
        stat_unc_ax = std::sqrt(sum_sq_ax / (n_samples - 1));
        stat_unc_ay = std::sqrt(sum_sq_ay / (n_samples - 1));
        stat_unc_az = std::sqrt(sum_sq_az / (n_samples - 1));
        stat_unc_alpha_norm = std::sqrt(sum_sq_norm / (n_samples - 1));
        
        std::cout << "Statistical uncertainties (from " << n_samples << " bootstrap samples):" << std::endl;
        std::cout << "  sigma(alpha_x) = " << (1e3 * stat_unc_ax) << " x 10^-3" << std::endl;
        std::cout << "  sigma(alpha_y) = " << (1e3 * stat_unc_ay) << " x 10^-3" << std::endl;
        std::cout << "  sigma(alpha_z) = " << (1e3 * stat_unc_az) << " x 10^-3" << std::endl;
        std::cout << "  sigma(|alpha|) = " << (1e3 * stat_unc_alpha_norm) << " x 10^-3" << std::endl;
    }

    std::cout << "\nCalculating weighted alpha sum for all models..." << std::endl;

    // Vektoren zum Speichern der gewichteten Alpha-Werte pro Modell
    std::vector<double> weighted_alpha_x_values;
    std::vector<double> weighted_alpha_y_values;
    std::vector<double> weighted_alpha_z_values;
    std::vector<double> weighted_alpha_norm_values; // für \overline{|\alpha|}
    std::vector<std::string> processed_models;

    // Referenzmodell zuerst verarbeiten - berechne gewichteten Durchschnitt direkt aus Histogrammen
    {
        std::string refModelName = "model0";
        double weighted_ax = 0.0;
        double weighted_ay = 0.0;
        double weighted_az = 0.0;
        double weighted_alpha_sq = 0.0; // für \int I_0 |\alpha|^2
        double total_weight = 0.0;

        for (int i = 1; i <= nx; ++i)
        {
            for (int j = 1; j <= ny; ++j)
            {
                double ax = hRefAlphaX->GetBinContent(i, j);
                double ay = hRefAlphaY->GetBinContent(i, j);
                double az = hRefAlphaZ->GetBinContent(i, j);

                // Verwende die Alpha-Norm als Gewicht (da wir keine separaten Intensitäten haben)
                double alpha_norm_sq = ax * ax + ay * ay + az * az;
                double weight = std::sqrt(alpha_norm_sq);

                if (!std::isnan(ax) && !std::isnan(ay) && !std::isnan(az) && weight > 0)
                {
                    weighted_ax += ax * weight;
                    weighted_ay += ay * weight;
                    weighted_az += az * weight;
                    weighted_alpha_sq += alpha_norm_sq * weight; // I_0 * |alpha|^2
                    total_weight += weight;
                }
            }
        }

        if (total_weight > 0)
        {
            weighted_alpha_x_values.push_back(weighted_ax / total_weight);
            weighted_alpha_y_values.push_back(weighted_ay / total_weight);
            weighted_alpha_z_values.push_back(weighted_az / total_weight);
            weighted_alpha_norm_values.push_back(std::sqrt(weighted_alpha_sq / total_weight));
            processed_models.push_back(refModelName);
            std::cout << refModelName << ": weighted_alpha_x = " << (weighted_ax / total_weight)
                      << ", weighted_alpha_y = " << (weighted_ay / total_weight)
                      << ", weighted_alpha_z = " << (weighted_az / total_weight)
                      << ", weighted_|alpha| = " << std::sqrt(weighted_alpha_sq / total_weight) << std::endl;
        }
    }

    // Alle anderen Modelle verarbeiten
    for (const auto &modelName : models)
    {
        if (modelName == "model0")
            continue;

        std::string fileName = "Root/" + modelName + "polarimetry_histograms.root";
        TFile *file = TFile::Open(fileName.c_str());

        if (!file || file->IsZombie())
        {
            continue;
        }

        TH2D *hAlphaX = (TH2D *)file->Get("hAlphaX");
        TH2D *hAlphaY = (TH2D *)file->Get("hAlphaY");
        TH2D *hAlphaZ = (TH2D *)file->Get("hAlphaZ");

        if (!hAlphaX || !hAlphaY || !hAlphaZ)
        {
            file->Close();
            continue;
        }

        double weighted_ax = 0.0;
        double weighted_ay = 0.0;
        double weighted_az = 0.0;
        double weighted_alpha_sq = 0.0; // für \int I_0 |\alpha|^2
        double total_weight = 0.0;

        for (int i = 1; i <= nx; ++i)
        {
            for (int j = 1; j <= ny; ++j)
            {
                double ax = hAlphaX->GetBinContent(i, j);
                double ay = hAlphaY->GetBinContent(i, j);
                double az = hAlphaZ->GetBinContent(i, j);

                // Verwende die Alpha-Norm als Gewicht
                double alpha_norm_sq = ax * ax + ay * ay + az * az;
                double weight = std::sqrt(alpha_norm_sq);

                if (!std::isnan(ax) && !std::isnan(ay) && !std::isnan(az) && weight > 0)
                {
                    weighted_ax += ax * weight;
                    weighted_ay += ay * weight;
                    weighted_az += az * weight;
                    weighted_alpha_sq += alpha_norm_sq * weight; // I_0 * |alpha|^2
                    total_weight += weight;
                }
            }
        }

        if (total_weight > 0)
        {
            weighted_alpha_x_values.push_back(weighted_ax / total_weight);
            weighted_alpha_y_values.push_back(weighted_ay / total_weight);
            weighted_alpha_z_values.push_back(weighted_az / total_weight);
            weighted_alpha_norm_values.push_back(std::sqrt(weighted_alpha_sq / total_weight));
            processed_models.push_back(modelName);
            std::cout << modelName << ": weighted_alpha_x = " << (weighted_ax / total_weight)
                      << ", weighted_alpha_y = " << (weighted_ay / total_weight)
                      << ", weighted_alpha_z = " << (weighted_az / total_weight)
                      << ", weighted_|alpha| = " << std::sqrt(weighted_alpha_sq / total_weight) << std::endl;
        }

        file->Close();
    }

    // Statistik für gewichtete Alpha-Werte berechnen und LaTeX-Tabelle ausgeben
    if (weighted_alpha_x_values.size() > 1)
    {
        double default_weighted_ax = weighted_alpha_x_values[0];
        double default_weighted_ay = weighted_alpha_y_values[0];
        double default_weighted_az = weighted_alpha_z_values[0];
        double default_alpha_norm = std::sqrt(default_weighted_ax * default_weighted_ax +
                                              default_weighted_ay * default_weighted_ay +
                                              default_weighted_az * default_weighted_az);

        double default_weighted_alpha_norm = weighted_alpha_norm_values[0]; // \overline{|\alpha|}

        // Calculate model uncertainties (min and max deviations from model0)
        double model_unc_ax_min = 0.0, model_unc_ax_max = 0.0;
        double model_unc_ay_min = 0.0, model_unc_ay_max = 0.0;
        double model_unc_az_min = 0.0, model_unc_az_max = 0.0;
        double model_unc_norm_min = 0.0, model_unc_norm_max = 0.0;

        for (size_t k = 1; k < weighted_alpha_x_values.size(); ++k)
        {
            double diff_ax = weighted_alpha_x_values[k] - default_weighted_ax;
            double diff_ay = weighted_alpha_y_values[k] - default_weighted_ay;
            double diff_az = weighted_alpha_z_values[k] - default_weighted_az;
            double diff_norm = weighted_alpha_norm_values[k] - default_weighted_alpha_norm;

            // Track min (most negative) and max (most positive) deviations
            if (diff_ax < model_unc_ax_min)
                model_unc_ax_min = diff_ax;
            if (diff_ax > model_unc_ax_max)
                model_unc_ax_max = diff_ax;

            if (diff_ay < model_unc_ay_min)
                model_unc_ay_min = diff_ay;
            if (diff_ay > model_unc_ay_max)
                model_unc_ay_max = diff_ay;

            if (diff_az < model_unc_az_min)
                model_unc_az_min = diff_az;
            if (diff_az > model_unc_az_max)
                model_unc_az_max = diff_az;

            if (diff_norm < model_unc_norm_min)
                model_unc_norm_min = diff_norm;
            if (diff_norm > model_unc_norm_max)
                model_unc_norm_max = diff_norm;
        }

        std::cout << "\n========== LaTeX Table ==========" << std::endl;
        std::cout << "\\begin{array}{r|rrrr|rrrr}" << std::endl;
        std::cout << "  \\textbf{Model}"
                  << " & \\overline{\\alpha}_x & \\overline{\\alpha}_y & \\overline{\\alpha}_z & \\overline{|\\alpha|}"
                  << " & \\Delta\\overline{\\alpha}_x & \\Delta\\overline{\\alpha}_y & \\Delta\\overline{\\alpha}_z"
                  << " & \\Delta\\overline{|\\alpha|} \\\\" << std::endl;
        std::cout << "  \\hline" << std::endl;

        // Default model (model0)
        {
            double ax_1e3 = 1e3 * default_weighted_ax;
            double ay_1e3 = 1e3 * default_weighted_ay;
            double az_1e3 = 1e3 * default_weighted_az;
            double abs_alpha_1e3 = 1e3 * default_weighted_alpha_norm;

            std::cout << "  \\textbf{0}";
            std::cout << " & " << std::fixed << std::setprecision(1) << std::showpos << ax_1e3;
            std::cout << " & " << ay_1e3;
            std::cout << " & " << az_1e3;
            std::cout << " & " << std::noshowpos << abs_alpha_1e3;
            std::cout << " \\\\" << std::endl;
        }

        // Alle anderen Modelle
        for (size_t k = 1; k < weighted_alpha_x_values.size(); ++k)
        {
            double ax = weighted_alpha_x_values[k];
            double ay = weighted_alpha_y_values[k];
            double az = weighted_alpha_z_values[k];
            double alpha_norm = weighted_alpha_norm_values[k]; // \overline{|\alpha|}

            double ax_1e3 = 1e3 * ax;
            double ay_1e3 = 1e3 * ay;
            double az_1e3 = 1e3 * az;
            double abs_alpha_1e3 = 1e3 * alpha_norm;

            double delta_ax_1e3 = 1e3 * (ax - default_weighted_ax);
            double delta_ay_1e3 = 1e3 * (ay - default_weighted_ay);
            double delta_az_1e3 = 1e3 * (az - default_weighted_az);
            double delta_norm_1e3 = 1e3 * (alpha_norm - default_weighted_alpha_norm);

            // Extract model number from name (e.g., "model5" -> 5)
            int model_num = std::stoi(processed_models[k].substr(5));

            std::cout << "  \\textbf{" << std::noshowpos << model_num << "}";
            std::cout << " & " << std::fixed << std::setprecision(1) << std::showpos << ax_1e3;
            std::cout << " & " << ay_1e3;
            std::cout << " & " << az_1e3;
            std::cout << " & " << std::noshowpos << abs_alpha_1e3;
            std::cout << " & " << std::fixed << std::setprecision(1) << std::showpos << delta_ax_1e3;
            std::cout << " & " << delta_ay_1e3;
            std::cout << " & " << delta_az_1e3;
            std::cout << " & " << delta_norm_1e3;
            std::cout << " \\\\" << std::endl;
        }

        std::cout << "\\end{array}" << std::endl;
        std::cout << "================================" << std::endl;

        // Zusätzlich: vollständige LaTeX-Tabelle für Paper
        std::cout << "\n========== Full LaTeX Table ==========" << std::endl;
        std::cout << "\\begin{table}[htbp]" << std::endl;
        std::cout << "  \\centering" << std::endl;
        std::cout << "  \\caption{Phase-space averaged polarimeter vector components and their deviations from the default model (model 0). All values are given in units of $10^{-3}$.}" << std::endl;
        std::cout << "  \\label{tab:model_uncertainties}" << std::endl;
        std::cout << "  \\begin{tabular}{r|rrrr|rrrr}" << std::endl;
        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "    \\textbf{Model}"
                  << " & $\\overline{\\alpha}_x$ & $\\overline{\\alpha}_y$ & $\\overline{\\alpha}_z$ & $\\overline{|\\alpha|}$"
                  << " & $\\Delta\\overline{\\alpha}_x$ & $\\Delta\\overline{\\alpha}_y$ & $\\Delta\\overline{\\alpha}_z$"
                  << " & $\\Delta\\overline{|\\alpha|}$ \\\\" << std::endl;
        std::cout << "    \\hline" << std::endl;

        // Default model (model0)
        {
            double ax_1e3 = 1e3 * default_weighted_ax;
            double ay_1e3 = 1e3 * default_weighted_ay;
            double az_1e3 = 1e3 * default_weighted_az;
            double abs_alpha_1e3 = 1e3 * default_weighted_alpha_norm;

            std::cout << "    \\textbf{0}";
            std::cout << " & " << std::fixed << std::setprecision(1) << std::showpos << ax_1e3;
            std::cout << " & " << ay_1e3;
            std::cout << " & " << az_1e3;
            std::cout << " & " << std::noshowpos << abs_alpha_1e3;
            std::cout << " & --- & --- & --- & ---";
            std::cout << " \\\\" << std::endl;
        }

        // Alle anderen Modelle
        for (size_t k = 1; k < weighted_alpha_x_values.size(); ++k)
        {
            double ax = weighted_alpha_x_values[k];
            double ay = weighted_alpha_y_values[k];
            double az = weighted_alpha_z_values[k];
            double alpha_norm = weighted_alpha_norm_values[k];

            double ax_1e3 = 1e3 * ax;
            double ay_1e3 = 1e3 * ay;
            double az_1e3 = 1e3 * az;
            double abs_alpha_1e3 = 1e3 * alpha_norm;

            double delta_ax_1e3 = 1e3 * (ax - default_weighted_ax);
            double delta_ay_1e3 = 1e3 * (ay - default_weighted_ay);
            double delta_az_1e3 = 1e3 * (az - default_weighted_az);
            double delta_norm_1e3 = 1e3 * (alpha_norm - default_weighted_alpha_norm);

            // Extract model number from name
            int model_num = std::stoi(processed_models[k].substr(5));

            std::cout << "    \\textbf{" << std::noshowpos << model_num << "}";
            std::cout << " & " << std::fixed << std::setprecision(1) << std::showpos << ax_1e3;
            std::cout << " & " << ay_1e3;
            std::cout << " & " << az_1e3;
            std::cout << " & " << std::noshowpos << abs_alpha_1e3;
            std::cout << " & " << std::fixed << std::setprecision(1) << std::showpos << delta_ax_1e3;
            std::cout << " & " << delta_ay_1e3;
            std::cout << " & " << delta_az_1e3;
            std::cout << " & " << delta_norm_1e3;
            std::cout << " \\\\" << std::endl;
        }

        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "  \\end{tabular}" << std::endl;
        std::cout << "\\end{table}" << std::endl;
        std::cout << "======================================" << std::endl;
        
        // Zusätzliche LaTeX-Ausgabe: model0 mit statistischen Unsicherheiten
        if (bootstrap_ax_values.size() > 1)
        {
            std::cout << "\n========== Model 0 with Statistical and Systematic Uncertainties ==========" << std::endl;
            std::cout << "$$" << std::endl;
            std::cout << "\\begin{array}{ccr}" << std::endl;
            
            double ax_1e3 = 1e3 * default_weighted_ax;
            double ay_1e3 = 1e3 * default_weighted_ay;
            double az_1e3 = 1e3 * default_weighted_az;
            double abs_alpha_1e3 = 1e3 * default_weighted_alpha_norm;
            
            double stat_ax_1e3 = 1e3 * stat_unc_ax;
            double stat_ay_1e3 = 1e3 * stat_unc_ay;
            double stat_az_1e3 = 1e3 * stat_unc_az;
            double stat_norm_1e3 = 1e3 * stat_unc_alpha_norm;
            
            double syst_ax_min_1e3 = 1e3 * model_unc_ax_min;
            double syst_ax_max_1e3 = 1e3 * model_unc_ax_max;
            double syst_ay_min_1e3 = 1e3 * model_unc_ay_min;
            double syst_ay_max_1e3 = 1e3 * model_unc_ay_max;
            double syst_az_min_1e3 = 1e3 * model_unc_az_min;
            double syst_az_max_1e3 = 1e3 * model_unc_az_max;
            double syst_norm_min_1e3 = 1e3 * model_unc_norm_min;
            double syst_norm_max_1e3 = 1e3 * model_unc_norm_max;
            
            // alpha_x
            std::cout << "  \\overline{\\alpha_x} & = & \\left(" << std::fixed << std::setprecision(1) << std::showpos 
                      << ax_1e3 << " \\pm " << std::noshowpos << stat_ax_1e3 
                      << "_{-" << std::abs(syst_ax_min_1e3) << "}^{+" << std::abs(syst_ax_max_1e3) << "}"
                      << " \\right) \\times 10^{-3} \\\\" << std::endl;
            
            // alpha_y
            std::cout << "  \\overline{\\alpha_y} & = & \\left(" << std::fixed << std::setprecision(1) << std::showpos 
                      << ay_1e3 << " \\pm " << std::noshowpos << stat_ay_1e3 
                      << "_{-" << std::abs(syst_ay_min_1e3) << "}^{+" << std::abs(syst_ay_max_1e3) << "}"
                      << " \\right) \\times 10^{-3} \\\\" << std::endl;
            
            // alpha_z
            std::cout << "  \\overline{\\alpha_z} & = & \\left(" << std::fixed << std::setprecision(1) << std::showpos 
                      << az_1e3 << " \\pm " << std::noshowpos << stat_az_1e3 
                      << "_{-" << std::abs(syst_az_min_1e3) << "}^{+" << std::abs(syst_az_max_1e3) << "}"
                      << " \\right) \\times 10^{-3} \\\\" << std::endl;
            
            // |alpha|
            std::cout << "  \\overline{\\left|\\alpha\\right|} & = & \\left(" << std::fixed << std::setprecision(1) << std::noshowpos 
                      << abs_alpha_1e3 << " \\pm " << stat_norm_1e3 
                      << "_{-" << std::abs(syst_norm_min_1e3) << "}^{+" << std::abs(syst_norm_max_1e3) << "}"
                      << " \\right) \\times 10^{-3} \\\\" << std::endl;
            
            std::cout << "\\end{array}" << std::endl;
            std::cout << "$$" << std::endl;
            std::cout << "==============================================================================" << std::endl;
            
            // Zusätzlich: Tabelle mit separaten Spalten für bessere Übersicht
            std::cout << "\n========== Model 0 (Table Format) ==========" << std::endl;
            std::cout << "\\begin{table}[htbp]" << std::endl;
            std::cout << "  \\centering" << std::endl;
            std::cout << "  \\caption{Phase-space averaged polarimeter vector components for model 0 with statistical and systematic uncertainties. All values are given in units of $10^{-3}$.}" << std::endl;
            std::cout << "  \\label{tab:model0_uncertainties}" << std::endl;
            std::cout << "  \\begin{tabular}{lccc}" << std::endl;
            std::cout << "    \\hline\\hline" << std::endl;
            std::cout << "    \\textbf{Component} & \\textbf{Value} & \\textbf{Stat.} & \\textbf{Syst.} \\\\" << std::endl;
            std::cout << "    \\hline" << std::endl;
            
            // alpha_x
            std::cout << "    $\\overline{\\alpha}_x$ & " << std::fixed << std::setprecision(1) << std::showpos << ax_1e3
                      << " & $\\pm$ " << std::noshowpos << stat_ax_1e3
                      << " & $_{-" << std::abs(syst_ax_min_1e3) << "}^{+" << std::abs(syst_ax_max_1e3) << "}$ \\\\" << std::endl;
            
            // alpha_y
            std::cout << "    $\\overline{\\alpha}_y$ & " << std::fixed << std::setprecision(1) << std::showpos << ay_1e3
                      << " & $\\pm$ " << std::noshowpos << stat_ay_1e3
                      << " & $_{-" << std::abs(syst_ay_min_1e3) << "}^{+" << std::abs(syst_ay_max_1e3) << "}$ \\\\" << std::endl;
            
            // alpha_z
            std::cout << "    $\\overline{\\alpha}_z$ & " << std::fixed << std::setprecision(1) << std::showpos << az_1e3
                      << " & $\\pm$ " << std::noshowpos << stat_az_1e3
                      << " & $_{-" << std::abs(syst_az_min_1e3) << "}^{+" << std::abs(syst_az_max_1e3) << "}$ \\\\" << std::endl;
            
            // |alpha|
            std::cout << "    $\\overline{|\\alpha|}$ & " << std::fixed << std::setprecision(1) << std::noshowpos << abs_alpha_1e3
                      << " & $\\pm$ " << stat_norm_1e3
                      << " & $_{-" << std::abs(syst_norm_min_1e3) << "}^{+" << std::abs(syst_norm_max_1e3) << "}$ \\\\" << std::endl;
            
            std::cout << "    \\hline\\hline" << std::endl;
            std::cout << "  \\end{tabular}" << std::endl;
            std::cout << "\\end{table}" << std::endl;
            std::cout << "==============================================" << std::endl;
        }
    }

    std::cout << "\nAnalysis complete!" << std::endl;

    refFile->Close();
}
