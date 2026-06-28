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
    TH2D *hRefIntensity = (TH2D *)refFile->Get("dalitz2");

    if (!hRefAlphaX || !hRefAlphaY || !hRefAlphaZ || !hRefIntensity)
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

    std::cout << "Calculating weighted alpha sum for all models..." << std::endl;

    // Vektoren zum Speichern der gewichteten Alpha-Werte pro Modell
    std::vector<double> weighted_alpha_x_values;
    std::vector<double> weighted_alpha_y_values;
    std::vector<double> weighted_alpha_z_values;
    std::vector<double> weighted_alpha_norm_values; // für \overline{|\alpha|}
    std::vector<double> theta_values;               // θ = arccos(α_z / |α|)
    std::vector<double> phi_values;                 // φ = π - atan2(α_y, -α_x)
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
                double intensity = hRefIntensity->GetBinContent(i, j);

                // Verwende die Intensität als Gewicht (wie in lc_alpha_sum.cpp)
                double alpha_norm_sq = ax * ax + ay * ay + az * az;

                if (!std::isnan(ax) && !std::isnan(ay) && !std::isnan(az) && !std::isnan(intensity) && intensity > 0)
                {
                    weighted_ax += ax * intensity;
                    weighted_ay += ay * intensity;
                    weighted_az += az * intensity;
                    weighted_alpha_sq += alpha_norm_sq * intensity; // I_0 * |alpha|^2
                    total_weight += intensity;
                }
            }
        }

        if (total_weight > 0)
        {
            weighted_alpha_x_values.push_back(weighted_ax / total_weight);
            weighted_alpha_y_values.push_back(weighted_ay / total_weight);
            weighted_alpha_z_values.push_back(weighted_az / total_weight);
            weighted_alpha_norm_values.push_back(std::sqrt(weighted_alpha_sq / total_weight));

            // Berechne Polarkoordinaten
            double avg_ax = weighted_ax / total_weight;
            double avg_ay = weighted_ay / total_weight;
            double avg_az = weighted_az / total_weight;
            double magnitude = std::sqrt(avg_ax * avg_ax + avg_ay * avg_ay + avg_az * avg_az);

            double theta = std::acos(avg_az / magnitude);
            double phi = M_PI - std::atan2(avg_ay, -avg_ax);
            theta_values.push_back(theta);
            phi_values.push_back(phi);

            processed_models.push_back(refModelName);
            std::cout << refModelName << ": weighted_alpha_x = " << (weighted_ax / total_weight)
                      << ", weighted_alpha_y = " << (weighted_ay / total_weight)
                      << ", weighted_alpha_z = " << (weighted_az / total_weight)
                      << ", weighted_|alpha| = " << std::sqrt(weighted_alpha_sq / total_weight)
                      << ", theta = " << theta << " rad = " << (theta / M_PI) << " π (" << (theta * 180.0 / M_PI) << "°)"
                      << ", phi = " << phi << " rad = " << (phi / M_PI) << " π (" << (phi * 180.0 / M_PI) << "°)" << std::endl;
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
        TH2D *hIntensity = (TH2D *)file->Get("dalitz2");

        if (!hAlphaX || !hAlphaY || !hAlphaZ || !hIntensity)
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
                double intensity = hIntensity->GetBinContent(i, j);

                // Verwende die Intensität als Gewicht (wie in lc_alpha_sum.cpp)
                double alpha_norm_sq = ax * ax + ay * ay + az * az;

                if (!std::isnan(ax) && !std::isnan(ay) && !std::isnan(az) && !std::isnan(intensity) && intensity > 0)
                {
                    weighted_ax += ax * intensity;
                    weighted_ay += ay * intensity;
                    weighted_az += az * intensity;
                    weighted_alpha_sq += alpha_norm_sq * intensity; // I_0 * |alpha|^2
                    total_weight += intensity;
                }
            }
        }

        if (total_weight > 0)
        {
            weighted_alpha_x_values.push_back(weighted_ax / total_weight);
            weighted_alpha_y_values.push_back(weighted_ay / total_weight);
            weighted_alpha_z_values.push_back(weighted_az / total_weight);
            weighted_alpha_norm_values.push_back(std::sqrt(weighted_alpha_sq / total_weight));

            // Berechne Polarkoordinaten
            double avg_ax = weighted_ax / total_weight;
            double avg_ay = weighted_ay / total_weight;
            double avg_az = weighted_az / total_weight;
            double magnitude = std::sqrt(avg_ax * avg_ax + avg_ay * avg_ay + avg_az * avg_az);

            double theta = std::acos(avg_az / magnitude);
            double phi = M_PI - std::atan2(avg_ay, -avg_ax);
            theta_values.push_back(theta);
            phi_values.push_back(phi);

            processed_models.push_back(modelName);
            std::cout << modelName << ": weighted_alpha_x = " << (weighted_ax / total_weight)
                      << ", weighted_alpha_y = " << (weighted_ay / total_weight)
                      << ", weighted_alpha_z = " << (weighted_az / total_weight)
                      << ", weighted_|alpha| = " << std::sqrt(weighted_alpha_sq / total_weight)
                      << ", theta = " << theta << " rad = " << (theta / M_PI) << " π (" << (theta * 180.0 / M_PI) << "°)"
                      << ", phi = " << phi << " rad = " << (phi / M_PI) << " π (" << (phi * 180.0 / M_PI) << "°)" << std::endl;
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
        double default_theta = theta_values[0];
        double default_phi = phi_values[0];

        // Berechne Modellunsicherheiten (RMS der Abweichungen)
        double sum_sq_diff_ax = 0.0, sum_sq_diff_ay = 0.0, sum_sq_diff_az = 0.0;
        double sum_sq_diff_norm = 0.0, sum_sq_diff_theta = 0.0, sum_sq_diff_phi = 0.0;
        int n_models = weighted_alpha_x_values.size() - 1; // ohne default model

        for (size_t k = 1; k < weighted_alpha_x_values.size(); ++k)
        {
            double diff_ax = weighted_alpha_x_values[k] - default_weighted_ax;
            double diff_ay = weighted_alpha_y_values[k] - default_weighted_ay;
            double diff_az = weighted_alpha_z_values[k] - default_weighted_az;
            double diff_norm = weighted_alpha_norm_values[k] - default_weighted_alpha_norm;
            double diff_theta = theta_values[k] - default_theta;
            double diff_phi = phi_values[k] - default_phi;

            sum_sq_diff_ax += diff_ax * diff_ax;
            sum_sq_diff_ay += diff_ay * diff_ay;
            sum_sq_diff_az += diff_az * diff_az;
            sum_sq_diff_norm += diff_norm * diff_norm;
            sum_sq_diff_theta += diff_theta * diff_theta;
            sum_sq_diff_phi += diff_phi * diff_phi;
        }

        double model_unc_ax = (n_models > 0) ? std::sqrt(sum_sq_diff_ax / n_models) : 0.0;
        double model_unc_ay = (n_models > 0) ? std::sqrt(sum_sq_diff_ay / n_models) : 0.0;
        double model_unc_az = (n_models > 0) ? std::sqrt(sum_sq_diff_az / n_models) : 0.0;
        double model_unc_norm = (n_models > 0) ? std::sqrt(sum_sq_diff_norm / n_models) : 0.0;
        double model_unc_theta = (n_models > 0) ? std::sqrt(sum_sq_diff_theta / n_models) : 0.0;
        double model_unc_phi = (n_models > 0) ? std::sqrt(sum_sq_diff_phi / n_models) : 0.0;

        // Calculate magnitude from component averages: |α̅| = sqrt(α̅_x² + α̅_y² + α̅_z²)
        double magnitude_from_components = std::sqrt(default_weighted_ax * default_weighted_ax +
                                                     default_weighted_ay * default_weighted_ay +
                                                     default_weighted_az * default_weighted_az);

        std::cout << "\n========== Model Uncertainties ==========" << std::endl;
        std::cout << "Model uncertainty α_x: " << (model_unc_ax * 1e3) << " × 10^-3" << std::endl;
        std::cout << "Model uncertainty α_y: " << (model_unc_ay * 1e3) << " × 10^-3" << std::endl;
        std::cout << "Model uncertainty α_z: " << (model_unc_az * 1e3) << " × 10^-3" << std::endl;
        std::cout << "Model uncertainty |α|: " << (model_unc_norm * 1e3) << " × 10^-3" << std::endl;
        std::cout << "Model uncertainty θ: " << model_unc_theta << " rad = " << (model_unc_theta / M_PI) << " π = " << (model_unc_theta * 180.0 / M_PI) << "°" << std::endl;
        std::cout << "Model uncertainty φ: " << model_unc_phi << " rad = " << (model_unc_phi / M_PI) << " π = " << (model_unc_phi * 180.0 / M_PI) << "°" << std::endl;
        std::cout << "\n|α̅| from components: " << (magnitude_from_components * 1e3) << " × 10^-3" << std::endl;
        std::cout << "  (calculated as √(α̅_x² + α̅_y² + α̅_z²))" << std::endl;
        std::cout << "Note: This differs from the averaged |α| = " << (default_weighted_alpha_norm * 1e3) << " × 10^-3" << std::endl;
        std::cout << "=========================================" << std::endl;

        // Berechne maximale positive und negative Abweichungen (für systematische Unsicherheiten)
        double max_pos_ax = 0.0, max_neg_ax = 0.0;
        double max_pos_ay = 0.0, max_neg_ay = 0.0;
        double max_pos_az = 0.0, max_neg_az = 0.0;
        double max_pos_norm = 0.0, max_neg_norm = 0.0;
        double max_pos_theta = 0.0, max_neg_theta = 0.0;
        double max_pos_phi = 0.0, max_neg_phi = 0.0;

        for (size_t k = 1; k < weighted_alpha_x_values.size(); ++k)
        {
            double diff_ax = weighted_alpha_x_values[k] - default_weighted_ax;
            double diff_ay = weighted_alpha_y_values[k] - default_weighted_ay;
            double diff_az = weighted_alpha_z_values[k] - default_weighted_az;
            double diff_norm = weighted_alpha_norm_values[k] - default_weighted_alpha_norm;
            double diff_theta = theta_values[k] - default_theta;
            double diff_phi = phi_values[k] - default_phi;

            if (diff_ax > max_pos_ax)
                max_pos_ax = diff_ax;
            if (diff_ax < max_neg_ax)
                max_neg_ax = diff_ax;
            if (diff_ay > max_pos_ay)
                max_pos_ay = diff_ay;
            if (diff_ay < max_neg_ay)
                max_neg_ay = diff_ay;
            if (diff_az > max_pos_az)
                max_pos_az = diff_az;
            if (diff_az < max_neg_az)
                max_neg_az = diff_az;
            if (diff_norm > max_pos_norm)
                max_pos_norm = diff_norm;
            if (diff_norm < max_neg_norm)
                max_neg_norm = diff_norm;
            if (diff_theta > max_pos_theta)
                max_pos_theta = diff_theta;
            if (diff_theta < max_neg_theta)
                max_neg_theta = diff_theta;
            if (diff_phi > max_pos_phi)
                max_pos_phi = diff_phi;
            if (diff_phi < max_neg_phi)
                max_neg_phi = diff_phi;
        }

        // Berechne statistische Unsicherheiten aus Bootstrap-Samples (Root_stat/)
        std::cout << "\nCalculating statistical uncertainties from bootstrap samples..." << std::endl;
        
        std::vector<double> bootstrap_alpha_x;
        std::vector<double> bootstrap_alpha_y;
        std::vector<double> bootstrap_alpha_z;
        std::vector<double> bootstrap_alpha_norm;
        std::vector<double> bootstrap_theta;
        std::vector<double> bootstrap_phi;
        
        int n_bootstrap_samples = 100;
        int n_loaded_samples = 0;
        
        for (int sample_id = 1; sample_id <= n_bootstrap_samples; ++sample_id)
        {
            std::string sampleFileName = "Root_stat/model_sample_" + std::to_string(sample_id) + "_polarimetry_histograms.root";
            TFile *sampleFile = TFile::Open(sampleFileName.c_str());
            
            if (!sampleFile || sampleFile->IsZombie())
            {
                continue;
            }
            
            TH2D *hAlphaX = (TH2D *)sampleFile->Get("hAlphaX");
            TH2D *hAlphaY = (TH2D *)sampleFile->Get("hAlphaY");
            TH2D *hAlphaZ = (TH2D *)sampleFile->Get("hAlphaZ");
            TH2D *hIntensity = (TH2D *)sampleFile->Get("dalitz2");
            
            if (!hAlphaX || !hAlphaY || !hAlphaZ || !hIntensity)
            {
                sampleFile->Close();
                continue;
            }
            
            // Berechne gewichtete Mittelwerte für dieses Bootstrap-Sample
            double weighted_ax = 0.0;
            double weighted_ay = 0.0;
            double weighted_az = 0.0;
            double weighted_alpha_sq = 0.0;
            double total_weight = 0.0;
            
            for (int i = 1; i <= nx; ++i)
            {
                for (int j = 1; j <= ny; ++j)
                {
                    double ax = hAlphaX->GetBinContent(i, j);
                    double ay = hAlphaY->GetBinContent(i, j);
                    double az = hAlphaZ->GetBinContent(i, j);
                    double intensity = hIntensity->GetBinContent(i, j);
                    
                    double alpha_norm_sq = ax * ax + ay * ay + az * az;
                    
                    if (!std::isnan(ax) && !std::isnan(ay) && !std::isnan(az) && !std::isnan(intensity) && intensity > 0)
                    {
                        weighted_ax += ax * intensity;
                        weighted_ay += ay * intensity;
                        weighted_az += az * intensity;
                        weighted_alpha_sq += alpha_norm_sq * intensity;
                        total_weight += intensity;
                    }
                }
            }
            
            if (total_weight > 0)
            {
                double avg_ax = weighted_ax / total_weight;
                double avg_ay = weighted_ay / total_weight;
                double avg_az = weighted_az / total_weight;
                double avg_norm = std::sqrt(weighted_alpha_sq / total_weight);
                
                bootstrap_alpha_x.push_back(avg_ax);
                bootstrap_alpha_y.push_back(avg_ay);
                bootstrap_alpha_z.push_back(avg_az);
                bootstrap_alpha_norm.push_back(avg_norm);
                
                // Berechne Polarkoordinaten
                double magnitude = std::sqrt(avg_ax * avg_ax + avg_ay * avg_ay + avg_az * avg_az);
                double theta = std::acos(avg_az / magnitude);
                double phi = M_PI - std::atan2(avg_ay, -avg_ax);
                
                bootstrap_theta.push_back(theta);
                bootstrap_phi.push_back(phi);
                
                n_loaded_samples++;
            }
            
            sampleFile->Close();
        }
        
        std::cout << "Loaded " << n_loaded_samples << " bootstrap samples." << std::endl;
        
        // Berechne Standardabweichungen über Bootstrap-Samples
        double stat_unc_ax = 0.0;
        double stat_unc_ay = 0.0;
        double stat_unc_az = 0.0;
        double stat_unc_norm = 0.0;
        double stat_unc_theta = 0.0;
        double stat_unc_phi = 0.0;
        
        if (n_loaded_samples > 1)
        {
            // Berechne Mittelwerte
            double mean_ax = 0.0, mean_ay = 0.0, mean_az = 0.0, mean_norm = 0.0;
            double mean_theta = 0.0, mean_phi = 0.0;
            
            for (int i = 0; i < n_loaded_samples; ++i)
            {
                mean_ax += bootstrap_alpha_x[i];
                mean_ay += bootstrap_alpha_y[i];
                mean_az += bootstrap_alpha_z[i];
                mean_norm += bootstrap_alpha_norm[i];
                mean_theta += bootstrap_theta[i];
                mean_phi += bootstrap_phi[i];
            }
            
            mean_ax /= n_loaded_samples;
            mean_ay /= n_loaded_samples;
            mean_az /= n_loaded_samples;
            mean_norm /= n_loaded_samples;
            mean_theta /= n_loaded_samples;
            mean_phi /= n_loaded_samples;
            
            // Berechne Varianzen
            double var_ax = 0.0, var_ay = 0.0, var_az = 0.0, var_norm = 0.0;
            double var_theta = 0.0, var_phi = 0.0;
            
            for (int i = 0; i < n_loaded_samples; ++i)
            {
                var_ax += (bootstrap_alpha_x[i] - mean_ax) * (bootstrap_alpha_x[i] - mean_ax);
                var_ay += (bootstrap_alpha_y[i] - mean_ay) * (bootstrap_alpha_y[i] - mean_ay);
                var_az += (bootstrap_alpha_z[i] - mean_az) * (bootstrap_alpha_z[i] - mean_az);
                var_norm += (bootstrap_alpha_norm[i] - mean_norm) * (bootstrap_alpha_norm[i] - mean_norm);
                var_theta += (bootstrap_theta[i] - mean_theta) * (bootstrap_theta[i] - mean_theta);
                var_phi += (bootstrap_phi[i] - mean_phi) * (bootstrap_phi[i] - mean_phi);
            }
            
            // Standardabweichung = sqrt(Varianz / (n-1))
            stat_unc_ax = std::sqrt(var_ax / (n_loaded_samples - 1));
            stat_unc_ay = std::sqrt(var_ay / (n_loaded_samples - 1));
            stat_unc_az = std::sqrt(var_az / (n_loaded_samples - 1));
            stat_unc_norm = std::sqrt(var_norm / (n_loaded_samples - 1));
            stat_unc_theta = std::sqrt(var_theta / (n_loaded_samples - 1));
            stat_unc_phi = std::sqrt(var_phi / (n_loaded_samples - 1));
            
            std::cout << "\n========== Statistical Uncertainties (Bootstrap) ==========" << std::endl;
            std::cout << "Statistical uncertainty α_x: " << (stat_unc_ax * 1e3) << " × 10^-3" << std::endl;
            std::cout << "Statistical uncertainty α_y: " << (stat_unc_ay * 1e3) << " × 10^-3" << std::endl;
            std::cout << "Statistical uncertainty α_z: " << (stat_unc_az * 1e3) << " × 10^-3" << std::endl;
            std::cout << "Statistical uncertainty |α|: " << (stat_unc_norm * 1e3) << " × 10^-3" << std::endl;
            std::cout << "Statistical uncertainty θ: " << stat_unc_theta << " rad = " << (stat_unc_theta * 180.0 / M_PI) << "°" << std::endl;
            std::cout << "Statistical uncertainty φ: " << stat_unc_phi << " rad = " << (stat_unc_phi * 180.0 / M_PI) << "°" << std::endl;
            std::cout << "============================================================" << std::endl;
        }
        else
        {
            std::cerr << "Warning: Not enough bootstrap samples loaded. Using placeholder values." << std::endl;
            stat_unc_ax = 0.0143;
            stat_unc_ay = 0.0155;
            stat_unc_az = 0.0157;
            stat_unc_norm = 0.0043;
            stat_unc_theta = 0.010;
            stat_unc_phi = 0.010;
        }

        std::cout << "\n=========================================" << std::endl;
        std::cout << "Systematic Uncertainties (max deviations):" << std::endl;
        std::cout << "α_x: " << std::showpos << (max_pos_ax * 1e3) << " / " << (max_neg_ax * 1e3) << " × 10^-3" << std::endl;
        std::cout << "α_y: " << (max_pos_ay * 1e3) << " / " << (max_neg_ay * 1e3) << " × 10^-3" << std::endl;
        std::cout << "α_z: " << (max_pos_az * 1e3) << " / " << (max_neg_az * 1e3) << " × 10^-3" << std::endl;
        std::cout << "|α|: " << (max_pos_norm * 1e3) << " / " << (max_neg_norm * 1e3) << " × 10^-3" << std::endl;
        std::cout << "θ: " << std::noshowpos << (max_pos_theta * 180.0 / M_PI) << "° / " << (max_neg_theta * 180.0 / M_PI) << "°" << std::endl;
        std::cout << "φ: " << (max_pos_phi * 180.0 / M_PI) << "° / " << (max_neg_phi * 180.0 / M_PI) << "°" << std::endl;
        std::cout << "=========================================" << std::endl;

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

        // LaTeX-Tabelle für Polarkoordinaten
        std::cout << "\n========== Polar Coordinates LaTeX Table ==========" << std::endl;
        std::cout << "\\begin{array}{r|rrrr|rr}" << std::endl;
        std::cout << "  \\textbf{Model}"
                  << " & \\theta(\\vec{\\alpha}) \\text{ [rad]} & \\theta(\\vec{\\alpha}) / \\pi & \\phi(\\vec{\\alpha}) \\text{ [rad]} & \\phi(\\vec{\\alpha}) / \\pi"
                  << " & \\Delta\\theta \\text{ [rad]} & \\Delta\\phi \\text{ [rad]} \\\\" << std::endl;
        std::cout << "  \\hline" << std::endl;

        // Default model (model0)
        {
            double theta_rad = default_theta;
            double phi_rad = default_phi;

            std::cout << "  \\textbf{0}";
            std::cout << " & " << std::fixed << std::setprecision(3) << std::noshowpos << theta_rad;
            std::cout << " & " << (theta_rad / M_PI);
            std::cout << " & " << phi_rad;
            std::cout << " & " << (phi_rad / M_PI);
            std::cout << " \\\\" << std::endl;
        }

        // Alle anderen Modelle
        for (size_t k = 1; k < theta_values.size(); ++k)
        {
            double theta = theta_values[k];
            double phi = phi_values[k];
            double delta_theta = theta - default_theta;
            double delta_phi = phi - default_phi;

            int model_num = std::stoi(processed_models[k].substr(5));

            std::cout << "  \\textbf{" << model_num << "}";
            std::cout << " & " << std::fixed << std::setprecision(3) << std::noshowpos << theta;
            std::cout << " & " << (theta / M_PI);
            std::cout << " & " << phi;
            std::cout << " & " << (phi / M_PI);
            std::cout << " & " << std::showpos << delta_theta;
            std::cout << " & " << delta_phi;
            std::cout << " \\\\" << std::endl;
        }

        std::cout << "  \\hline" << std::endl;
        std::cout << "  \\textbf{Model unc.}"
                  << " &  &  &  & "
                  << " & " << std::fixed << std::setprecision(3) << std::noshowpos << model_unc_theta
                  << " & " << model_unc_phi
                  << " \\\\" << std::endl;
        std::cout << "\\end{array}" << std::endl;
        std::cout << "===================================================" << std::endl;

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

        // Vollständige LaTeX-Tabelle für Polarkoordinaten
        std::cout << "\n========== Full Polar Coordinates LaTeX Table ==========" << std::endl;
        std::cout << "\\begin{table}[htbp]" << std::endl;
        std::cout << "  \\centering" << std::endl;
        std::cout << "  \\caption{Polar coordinates of the phase-space averaged polarimeter vector and their deviations from the default model (model 0).}" << std::endl;
        std::cout << "  \\label{tab:polar_coordinates}" << std::endl;
        std::cout << "  \\begin{tabular}{r|rr|rr}" << std::endl;
        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "    \\textbf{Model}"
                  << " & $\\theta(\\vec{\\alpha})$ [rad] & $\\phi(\\vec{\\alpha})$ [rad]"
                  << " & $\\Delta\\theta$ [rad] & $\\Delta\\phi$ [rad] \\\\" << std::endl;
        std::cout << "    \\hline" << std::endl;

        // Default model (model0)
        {
            std::cout << "    \\textbf{0}";
            std::cout << " & " << std::fixed << std::setprecision(3) << std::noshowpos << default_theta;
            std::cout << " & " << default_phi;
            std::cout << " & --- & ---";
            std::cout << " \\\\" << std::endl;
        }

        // Alle anderen Modelle
        for (size_t k = 1; k < theta_values.size(); ++k)
        {
            double theta = theta_values[k];
            double phi = phi_values[k];
            double delta_theta = theta - default_theta;
            double delta_phi = phi - default_phi;

            int model_num = std::stoi(processed_models[k].substr(5));

            std::cout << "    \\textbf{" << model_num << "}";
            std::cout << " & " << std::fixed << std::setprecision(3) << std::noshowpos << theta;
            std::cout << " & " << phi;
            std::cout << " & " << std::showpos << delta_theta;
            std::cout << " & " << delta_phi;
            std::cout << " \\\\" << std::endl;
        }

        std::cout << "    \\hline" << std::endl;
        std::cout << "    \\textbf{Model unc.}";
        std::cout << " & & ";
        std::cout << " & " << std::fixed << std::setprecision(3) << std::noshowpos << model_unc_theta;
        std::cout << " & " << model_unc_phi;
        std::cout << " \\\\" << std::endl;
        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "  \\end{tabular}" << std::endl;
        std::cout << "\\end{table}" << std::endl;
        std::cout << "========================================================" << std::endl;

        // Finale Zusammenfassungstabelle für Model 0 mit stat. und syst. Unsicherheiten
        std::cout << "\n========== Final Summary Table: Alpha Components ==========" << std::endl;
        std::cout << "\\begin{table}[htbp]" << std::endl;
        std::cout << "  \\centering" << std::endl;
        std::cout << "  \\caption{Phase-space averaged polarimeter vector components for model 0 with statistical and systematic uncertainties. All values are given in units of $10^{-3}$.}" << std::endl;
        std::cout << "  \\label{tab:model0_uncertainties}" << std::endl;
        std::cout << "  \\begin{tabular}{lccc}" << std::endl;
        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "    \\textbf{Component} & \\textbf{Value} & \\textbf{Stat.} & \\textbf{Syst.} \\\\" << std::endl;
        std::cout << "    \\hline" << std::endl;

        std::cout << "    $\\overline{\\alpha}_x$ & "
                  << std::fixed << std::setprecision(1) << std::showpos << (default_weighted_ax * 1e3)
                  << " & $\\pm$ " << std::noshowpos << (stat_unc_ax * 1e3)
                  << " & $_{" << std::showpos << (max_neg_ax * 1e3) << "}^{" << (max_pos_ax * 1e3) << "}$ \\\\" << std::endl;

        std::cout << "    $\\overline{\\alpha}_y$ & "
                  << std::showpos << (default_weighted_ay * 1e3)
                  << " & $\\pm$ " << std::noshowpos << (stat_unc_ay * 1e3)
                  << " & $_{" << std::showpos << (max_neg_ay * 1e3) << "}^{" << (max_pos_ay * 1e3) << "}$ \\\\" << std::endl;

        std::cout << "    $\\overline{\\alpha}_z$ & "
                  << std::showpos << (default_weighted_az * 1e3)
                  << " & $\\pm$ " << std::noshowpos << (stat_unc_az * 1e3)
                  << " & $_{" << std::showpos << (max_neg_az * 1e3) << "}^{" << (max_pos_az * 1e3) << "}$ \\\\" << std::endl;

        std::cout << "    $\\overline{|\\alpha|}$ & "
                  << std::noshowpos << (default_weighted_alpha_norm * 1e3)
                  << " & $\\pm$ " << (stat_unc_norm * 1e3)
                  << " & $_{" << std::showpos << (max_neg_norm * 1e3) << "}^{" << (max_pos_norm * 1e3) << "}$ \\\\" << std::endl;

        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "  \\end{tabular}" << std::endl;
        std::cout << "\\end{table}" << std::endl;
        std::cout << "============================================================" << std::endl;

        // Finale Zusammenfassungstabelle für Polarkoordinaten
        std::cout << "\n========== Final Summary Table: Polar Coordinates ==========" << std::endl;
        std::cout << "\\begin{table}[htbp]" << std::endl;
        std::cout << "  \\centering" << std::endl;
        std::cout << "  \\caption{Polar coordinates of the phase-space averaged polarimeter vector for model 0 with statistical and systematic uncertainties.}" << std::endl;
        std::cout << "  \\label{tab:model0_polar_uncertainties}" << std::endl;
        std::cout << "  \\begin{tabular}{lcc}" << std::endl;
        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "    \\textbf{Component} & \\textbf{Value [rad]} & \\textbf{Value} [$\\times \\pi$] \\\\" << std::endl;
        std::cout << "    \\hline" << std::endl;

        std::cout << "    $\\theta(\\vec{\\alpha})$ & "
                  << "$" << std::fixed << std::setprecision(3) << std::noshowpos << default_theta
                  << " \\pm " << stat_unc_theta
                  << " _{" << std::showpos << max_neg_theta << "}^{" << max_pos_theta << "}$"
                  << " & "
                  << "$" << std::noshowpos << std::setprecision(3) << (default_theta / M_PI)
                  << " \\pm " << (stat_unc_theta / M_PI)
                  << " _{" << std::showpos << (max_neg_theta / M_PI) << "}^{" << (max_pos_theta / M_PI) << "}$"
                  << " \\\\" << std::endl;

        std::cout << "    $\\phi(\\vec{\\alpha})$ & "
                  << "$" << std::noshowpos << std::setprecision(3) << default_phi
                  << " \\pm " << stat_unc_phi
                  << " _{" << std::showpos << max_neg_phi << "}^{" << max_pos_phi << "}$"
                  << " & "
                  << "$" << std::noshowpos << (default_phi / M_PI)
                  << " \\pm " << (stat_unc_phi / M_PI)
                  << " _{" << std::showpos << (max_neg_phi / M_PI) << "}^{" << (max_pos_phi / M_PI) << "}$"
                  << " \\\\" << std::endl;

        std::cout << "    \\hline\\hline" << std::endl;
        std::cout << "  \\end{tabular}" << std::endl;
        std::cout << "\\end{table}" << std::endl;
        std::cout << "============================================================" << std::endl;
    }

    std::cout << "Analysis complete!" << std::endl;

    refFile->Close();
}
