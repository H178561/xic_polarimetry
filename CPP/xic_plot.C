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
#include <limits>

void xic_plot()
{
    gStyle->SetOptStat(0);

    std::string Model = "model29";

    std::cout << "Loading Xi_c " << Model << " histograms..." << std::endl;
    std::string outputfolder = "Plots/Xic/modelplots/" + Model + "/";

    // Create output directory if it doesn't exist
    std::string mkdirCommand = "mkdir -p " + outputfolder;
    system(mkdirCommand.c_str());

    // Model0 laden
    std::string fileName = "Root/" + Model + "polarimetry_histograms.root";
    TFile *file = TFile::Open(fileName.c_str());
    if (!file || file->IsZombie())
    {
        std::cerr << "Error: Could not open file " << fileName << std::endl;
        return;
    }

    // Load histograms
    TH2D *hDalitz = (TH2D *)file->Get("dalitz2");
    TH2D *hAlphaX = (TH2D *)file->Get("hAlphaX");
    TH2D *hAlphaY = (TH2D *)file->Get("hAlphaY");
    TH2D *hAlphaZ = (TH2D *)file->Get("hAlphaZ");
    TH2D *hAlphaAbs = (TH2D *)file->Get("hAlphaAbs");
    TH2D *hItimesAlphaX = (TH2D *)file->Get("hItimesAlphaX");
    TH2D *hItimesAlphaY = (TH2D *)file->Get("hItimesAlphaY");
    TH2D *hItimesAlphaZ = (TH2D *)file->Get("hItimesAlphaZ");

    if (!hDalitz || !hAlphaX || !hAlphaY || !hAlphaZ || !hAlphaAbs ||
        !hItimesAlphaX || !hItimesAlphaY || !hItimesAlphaZ)
    {
        std::cerr << "Error: Could not load all histograms from " << fileName << std::endl;
        file->Close();
        return;
    }

    std::cout << "All histograms loaded successfully." << std::endl;

    // Get histogram dimensions
    int nx = hAlphaAbs->GetNbinsX();
    int ny = hAlphaAbs->GetNbinsY();
    double xmin = hAlphaAbs->GetXaxis()->GetXmin();
    double xmax = hAlphaAbs->GetXaxis()->GetXmax();
    double ymin = hAlphaAbs->GetYaxis()->GetXmin();
    double ymax = hAlphaAbs->GetYaxis()->GetXmax();

    // Create I*|alpha| histogram
    TH2D *hItimesAlphaAbs = new TH2D("hItimesAlphaAbs",
                                     "#Xi_{c}, I #times |#alpha|; m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                                     nx, xmin, xmax, ny, ymin, ymax);

    // Calculate I*|alpha| and mask bins outside Dalitz region
    for (int i = 1; i <= nx; ++i)
    {
        for (int j = 1; j <= ny; ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            double alpha_abs = hAlphaAbs->GetBinContent(i, j);

            // Check if bin is outside Dalitz region (intensity = 0 or NaN)
            bool outside_dalitz = (intensity <= 0 || std::isnan(intensity));

            if (outside_dalitz)
            {
                // Set all histograms to NaN for bins outside Dalitz region
                hDalitz->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaX->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaY->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaZ->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hAlphaAbs->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaX->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaY->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaZ->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
                hItimesAlphaAbs->SetBinContent(i, j, std::numeric_limits<double>::quiet_NaN());
            }
            else if (!std::isnan(alpha_abs))
            {
                hItimesAlphaAbs->SetBinContent(i, j, intensity * alpha_abs);
            }
        }
    }

    std::cout << "Creating plots..." << std::endl;

    // Set NaN bins outside Dalitz region to be invisible
    // by setting minimum value that will be rendered as white
    for (int i = 1; i <= hDalitz->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hDalitz->GetNbinsY(); ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            if (std::isnan(intensity) || intensity <= 0)
            {
                hDalitz->SetBinContent(i, j, 0);
            }
        }
    }

    // 1. Dalitz Plot
    TCanvas *c_dalitz = new TCanvas("c_dalitz", "Dalitz Plot", 800, 800);
    c_dalitz->SetRightMargin(0.15);
    hDalitz->SetMinimum(0.01);
    hDalitz->SetTitle("");
    hDalitz->Draw("COLZ");
    c_dalitz->SaveAs((outputfolder + "dalitz_plot.png").c_str());

    // 2. Alpha components (3-panel plot)
    TCanvas *c_components = new TCanvas("c_components", "Alpha Components", 2400, 800);
    c_components->Divide(3, 1);

    // Find global min/max for valid bins only
    double alpha_min = 1e10;
    double alpha_max = -1e10;
    for (int i = 1; i <= hAlphaX->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hAlphaX->GetNbinsY(); ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            if (!std::isnan(intensity) && intensity > 0)
            {
                double valX = hAlphaX->GetBinContent(i, j);
                double valY = hAlphaY->GetBinContent(i, j);
                double valZ = hAlphaZ->GetBinContent(i, j);
                if (!std::isnan(valX))
                {
                    alpha_min = std::min({alpha_min, valX, valY, valZ});
                    alpha_max = std::max({alpha_max, valX, valY, valZ});
                }
            }
        }
    }
    double alpha_range = std::max(std::abs(alpha_min), std::abs(alpha_max));

    // Set bins outside Dalitz to value below range
    for (int i = 1; i <= hAlphaX->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hAlphaX->GetNbinsY(); ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            if (std::isnan(intensity) || intensity <= 0)
            {
                hAlphaX->SetBinContent(i, j, -alpha_range * 1.5);
                hAlphaY->SetBinContent(i, j, -alpha_range * 1.5);
                hAlphaZ->SetBinContent(i, j, -alpha_range * 1.5);
            }
        }
    }

    c_components->cd(1);
    gPad->SetRightMargin(0.15);
    hAlphaX->SetTitle("");
    hAlphaX->SetMinimum(-alpha_range);
    hAlphaX->SetMaximum(alpha_range);
    hAlphaX->Draw("COLZ");

    c_components->cd(2);
    gPad->SetRightMargin(0.15);
    hAlphaY->SetTitle("");
    hAlphaY->SetMinimum(-alpha_range);
    hAlphaY->SetMaximum(alpha_range);
    hAlphaY->Draw("COLZ");

    c_components->cd(3);
    gPad->SetRightMargin(0.15);
    hAlphaZ->SetTitle("");
    hAlphaZ->SetMinimum(-alpha_range);
    hAlphaZ->SetMaximum(alpha_range);
    hAlphaZ->Draw("COLZ");

    c_components->SaveAs((outputfolder + "alpha_components.png").c_str());

    // 3. Alpha absolute value
    TCanvas *c_alpha_abs = new TCanvas("c_alpha_abs", "Alpha Absolute", 800, 800);
    c_alpha_abs->SetRightMargin(0.15);

    // Set bins outside Dalitz
    for (int i = 1; i <= hAlphaAbs->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hAlphaAbs->GetNbinsY(); ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            if (std::isnan(intensity) || intensity <= 0)
            {
                hAlphaAbs->SetBinContent(i, j, -0.1);
            }
        }
    }

    hAlphaAbs->SetTitle("");
    hAlphaAbs->SetMinimum(0);
    hAlphaAbs->Draw("COLZ");
    c_alpha_abs->SaveAs((outputfolder + "alpha_abs.png").c_str());

    // 4. Vector Field with arrows
    TCanvas *c_vector = new TCanvas("c_vector", "Polarimetry Vector Field", 800, 800);
    c_vector->SetRightMargin(0.15);
    hAlphaAbs->Draw("COLZ");

    // Draw arrows
    int stride = 6;
    double max_alpha_abs = hAlphaAbs->GetMaximum();
    double base_arrow_length = 0.15 * (xmax - xmin) / nx;

    for (int i = 1; i <= nx; i += stride)
    {
        for (int j = 1; j <= ny; j += stride)
        {
            double s23 = hAlphaAbs->GetXaxis()->GetBinCenter(i);
            double s13 = hAlphaAbs->GetYaxis()->GetBinCenter(j);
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
                arrow->SetLineColor(kBlack);
                arrow->SetLineWidth(1 + (int)(3 * alpha_abs / max_alpha_abs));
                arrow->Draw();
            }
        }
    }

    hAlphaAbs->SetTitle("");
    // Same boundaries as hFrame
    hAlphaAbs->GetXaxis()->SetRangeUser(xmin - 0.05, xmax + 0.05);
    hAlphaAbs->GetYaxis()->SetRangeUser(ymin - 0.05, ymax + 0.05);
    c_vector->SaveAs((outputfolder + "vectorfield.png").c_str());

    // 4b. Vector Field without background (only arrows)
    TCanvas *c_vector_only = new TCanvas("c_vector_only", "Polarimetry Vector Field - Arrows Only", 800, 800);
    c_vector_only->SetRightMargin(0.15);

    // Create empty frame for the plot area
    TH2D *hFrame = new TH2D("hFrame", "Polarimetry Vector Field #Xi_{c} (X: #alpha_{x}, Z: #alpha_{z}); m^{2}(K#pi) [GeV^{2}]; m^{2}(pK) [GeV^{2}]",
                            nx, xmin - 0.05, xmax + 0.05, ny, ymin - 0.05, ymax + 0.05);
    hFrame->SetStats(0);
    hFrame->Draw();

    // Draw arrows (same as before)
    for (int i = 1; i <= nx; i += stride)
    {
        for (int j = 1; j <= ny; j += stride)
        {
            double s23 = hAlphaAbs->GetXaxis()->GetBinCenter(i);
            double s13 = hAlphaAbs->GetYaxis()->GetBinCenter(j);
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
                arrow->SetLineColor(kBlack);
                arrow->SetLineWidth(1 + (int)(3 * alpha_abs / max_alpha_abs));
                arrow->Draw();
            }
        }
    }
    hFrame->SetTitle("");
    c_vector_only->SaveAs((outputfolder + "vectorfield_arrows_only.png").c_str());

    // 5. I*|alpha|
    TCanvas *c_I_alpha_abs = new TCanvas("c_I_alpha_abs", "I times Alpha Abs", 800, 800);
    c_I_alpha_abs->SetRightMargin(0.15);

    // Set bins outside Dalitz
    for (int i = 1; i <= hItimesAlphaAbs->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hItimesAlphaAbs->GetNbinsY(); ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            if (std::isnan(intensity) || intensity <= 0)
            {
                hItimesAlphaAbs->SetBinContent(i, j, -1);
            }
        }
    }
    hItimesAlphaAbs->SetTitle("");
    hItimesAlphaAbs->SetMinimum(0);
    hItimesAlphaAbs->Draw("COLZ");
    c_I_alpha_abs->SaveAs((outputfolder + "I_times_alpha_abs.png").c_str());

    // 6. I*alpha components (3-panel plot)
    TCanvas *c_I_components = new TCanvas("c_I_components", "I times Alpha Components", 2400, 800);
    c_I_components->Divide(3, 1);

    // Find global min/max for I*alpha valid bins
    double Ialpha_min = 1e10;
    double Ialpha_max = -1e10;
    for (int i = 1; i <= hItimesAlphaX->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hItimesAlphaX->GetNbinsY(); ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            if (!std::isnan(intensity) && intensity > 0)
            {
                double valX = hItimesAlphaX->GetBinContent(i, j);
                double valY = hItimesAlphaY->GetBinContent(i, j);
                double valZ = hItimesAlphaZ->GetBinContent(i, j);
                if (!std::isnan(valX))
                {
                    Ialpha_min = std::min({Ialpha_min, valX, valY, valZ});
                    Ialpha_max = std::max({Ialpha_max, valX, valY, valZ});
                }
            }
        }
    }
    double Ialpha_range = std::max(std::abs(Ialpha_min), std::abs(Ialpha_max));

    // Set bins outside Dalitz
    for (int i = 1; i <= hItimesAlphaX->GetNbinsX(); ++i)
    {
        for (int j = 1; j <= hItimesAlphaX->GetNbinsY(); ++j)
        {
            double intensity = hDalitz->GetBinContent(i, j);
            if (std::isnan(intensity) || intensity <= 0)
            {
                hItimesAlphaX->SetBinContent(i, j, -Ialpha_range * 1.5);
                hItimesAlphaY->SetBinContent(i, j, -Ialpha_range * 1.5);
                hItimesAlphaZ->SetBinContent(i, j, -Ialpha_range * 1.5);
            }
        }
    }

    c_I_components->cd(1);
    gPad->SetRightMargin(0.15);
    hItimesAlphaX->SetTitle("");
    hItimesAlphaX->SetMinimum(-Ialpha_range);
    hItimesAlphaX->SetMaximum(Ialpha_range);
    hItimesAlphaX->Draw("COLZ");

    c_I_components->cd(2);
    gPad->SetRightMargin(0.15);
    hItimesAlphaY->SetTitle("");
    hItimesAlphaY->SetMinimum(-Ialpha_range);
    hItimesAlphaY->SetMaximum(Ialpha_range);
    hItimesAlphaY->Draw("COLZ");

    c_I_components->cd(3);
    gPad->SetRightMargin(0.15);
    hItimesAlphaZ->SetTitle("");
    hItimesAlphaZ->SetMinimum(-Ialpha_range);
    hItimesAlphaZ->SetMaximum(Ialpha_range);
    hItimesAlphaZ->Draw("COLZ");

    c_I_components->SaveAs((outputfolder + "I_times_alpha_components.png").c_str());

    std::cout << "\nDone! All plots saved to " + outputfolder + ":" << std::endl;
    std::cout << "  - dalitz_plot.png" << std::endl;
    std::cout << "  - alpha_components.png (3-panel: alpha_x, alpha_y, alpha_z)" << std::endl;
    std::cout << "  - alpha_abs.png (|alpha|)" << std::endl;
    std::cout << "  - vectorfield.png (with arrows)" << std::endl;
    std::cout << "  - vectorfield_arrows_only.png (arrows only, no background)" << std::endl;
    std::cout << "  - I_times_alpha_abs.png" << std::endl;
    std::cout << "  - I_times_alpha_components.png (3-panel)" << std::endl;

    // Cleanup - just close file, let ROOT handle the rest
    file->Close();
}
