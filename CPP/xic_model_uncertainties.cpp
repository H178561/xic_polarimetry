#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <map>
#include <algorithm>
#include <sstream>
#include <iomanip>

using json = nlohmann::json;

struct ComponentData
{
    std::string name;
    double mean;
    double stddev;
    int n_points;
};

struct ModelData
{
    std::string model_name;
    double total_intensity_mean;
    double total_intensity_stddev;
    std::vector<ComponentData> components;
};

int main(int argc, char const *argv[])
{
    // Parse command line arguments
    bool generate_output = true;
    if (argc > 1)
    {
        std::string arg1(argv[1]);
        if (arg1 == "--no-output" || arg1 == "-n")
        {
            generate_output = false;
            std::cout << "Output file generation disabled." << std::endl;
        }
    }

    // Load results from JSON file
    std::string input_filename = "json/component_intensities_results.json";
    std::ifstream input_file(input_filename);

    if (!input_file)
    {
        std::cerr << "Error: Could not open " << input_filename << std::endl;
        std::cerr << "Please run xic_component_intensities first!" << std::endl;
        return 1;
    }

    json data;
    try
    {
        input_file >> data;
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error parsing JSON: " << e.what() << std::endl;
        return 1;
    }

    std::cout << "Loaded component intensity results from " << input_filename << std::endl;

    // Parse all models
    std::vector<ModelData> all_models;

    for (auto &[key, value] : data.items())
    {
        ModelData model;
        model.model_name = value["model_name"];
        model.total_intensity_mean = value["total_intensity_mean"];
        model.total_intensity_stddev = value["total_intensity_stddev"];

        for (const auto &comp : value["components"])
        {
            ComponentData comp_data;
            comp_data.name = comp["name"];
            comp_data.mean = comp["mean"];
            comp_data.stddev = comp["stddev"];
            comp_data.n_points = comp["n_points"];
            model.components.push_back(comp_data);
        }

        all_models.push_back(model);
    }

    // Sort models by numeric value (not alphabetically)
    std::sort(all_models.begin(), all_models.end(),
              [](const ModelData &a, const ModelData &b)
              {
                  // Extract number from "modelX" string
                  int num_a = std::stoi(a.model_name.substr(5)); // Skip "model"
                  int num_b = std::stoi(b.model_name.substr(5));
                  return num_a < num_b;
              });

    if (all_models.empty())
    {
        std::cerr << "Error: No models found in data!" << std::endl;
        return 1;
    }

    // Reference model is model0
    const ModelData &reference_model = all_models[0];

    if (reference_model.model_name != "model0")
    {
        std::cerr << "Warning: First model is not model0 (it's "
                  << reference_model.model_name << ")" << std::endl;
    }

    std::cout << "\nReference Model: " << reference_model.model_name << std::endl;
    std::cout << "Number of models: " << all_models.size() << std::endl;

    // Build map of component names to reference values for quick lookup
    std::map<std::string, double> reference_components;
    for (const auto &comp : reference_model.components)
    {
        // Store as percentage of total intensity
        double percentage = (comp.mean / reference_model.total_intensity_mean) * 100.0;
        reference_components[comp.name] = percentage;
    }

    std::cout << "\n========================================" << std::endl;
    std::cout << "Reference Component Intensities (model0):" << std::endl;
    std::cout << "========================================" << std::endl;

    for (const auto &comp : reference_model.components)
    {
        double percentage = (comp.mean / reference_model.total_intensity_mean) * 100.0;
        double percentage_error = (comp.stddev / reference_model.total_intensity_mean) * 100.0;
        std::cout << comp.name << ": " << percentage << " ± " << percentage_error << " %" << std::endl;
    }

    // Calculate model uncertainties
    std::cout << "\n========================================" << std::endl;
    std::cout << "Model Uncertainties (Deviation from model0):" << std::endl;
    std::cout << "========================================" << std::endl;

    // For each component, calculate statistics across all models
    std::map<std::string, std::vector<double>> component_deviations;

    // Initialize
    for (const auto &comp : reference_model.components)
    {
        component_deviations[comp.name] = std::vector<double>();
    }

    // Calculate deviations for each model (excluding model0)
    for (size_t i = 1; i < all_models.size(); i++)
    {
        const auto &model = all_models[i];

        std::cout << "\n--- " << model.model_name << " ---" << std::endl;

        for (const auto &comp : model.components)
        {
            if (reference_components.find(comp.name) != reference_components.end())
            {
                double percentage = (comp.mean / model.total_intensity_mean) * 100.0;
                double reference_percentage = reference_components[comp.name];
                double deviation = percentage - reference_percentage;

                component_deviations[comp.name].push_back(deviation);

                std::cout << comp.name << ": " << percentage << " % (Δ = "
                          << (deviation >= 0 ? "+" : "") << deviation << " %)" << std::endl;
            }
        }
    }

    // Calculate maximum absolute deviation as model uncertainty
    std::cout << "\n========================================" << std::endl;
    std::cout << "Model Uncertainty Summary (Maximum absolute deviation):" << std::endl;
    std::cout << "========================================" << std::endl;

    json uncertainty_output;

    for (const auto &comp : reference_model.components)
    {
        const auto &deviations = component_deviations[comp.name];

        if (deviations.empty())
        {
            std::cout << comp.name << ": No deviation data" << std::endl;
            continue;
        }

        // Calculate mean deviation
        double mean_deviation = 0.0;
        for (const auto &dev : deviations)
        {
            mean_deviation += dev;
        }
        mean_deviation /= deviations.size();

        // Calculate RMS deviation (still calculate for JSON output)
        double rms_deviation = 0.0;
        for (const auto &dev : deviations)
        {
            rms_deviation += dev * dev;
        }
        rms_deviation = std::sqrt(rms_deviation / deviations.size());

        // Calculate min and max deviation
        double min_dev = *std::min_element(deviations.begin(), deviations.end());
        double max_dev = *std::max_element(deviations.begin(), deviations.end());

        // Calculate maximum absolute deviation as model uncertainty
        double max_abs_deviation = std::max(std::abs(min_dev), std::abs(max_dev));

        // Calculate average of absolute deviations (like LHCb paper)
        double avg_abs_deviation = 0.0;
        for (const auto &dev : deviations)
        {
            avg_abs_deviation += std::abs(dev);
        }
        avg_abs_deviation /= deviations.size();

        double reference_percentage = reference_components[comp.name];
        double stat_error = (reference_model.components[0].stddev / reference_model.total_intensity_mean) * 100.0;

        std::cout << comp.name << ":" << std::endl;
        std::cout << "  Reference (model0): " << reference_percentage << " %" << std::endl;
        std::cout << "  Mean deviation: " << mean_deviation << " %" << std::endl;
        std::cout << "  Average absolute deviation: " << avg_abs_deviation << " %" << std::endl;
        std::cout << "  Maximum absolute deviation (model uncertainty): " << max_abs_deviation << " %" << std::endl;
        std::cout << "  RMS deviation: " << rms_deviation << " %" << std::endl;
        std::cout << "  Range: [" << min_dev << ", " << max_dev << "] %" << std::endl;
        std::cout << "  Number of models: " << deviations.size() << std::endl;

        // Store in JSON
        json comp_json;
        comp_json["name"] = comp.name;
        comp_json["reference_percentage"] = reference_percentage;
        comp_json["mean_deviation"] = mean_deviation;
        comp_json["avg_abs_deviation"] = avg_abs_deviation;
        comp_json["max_abs_deviation"] = max_abs_deviation;
        comp_json["rms_deviation"] = rms_deviation;
        comp_json["min_deviation"] = min_dev;
        comp_json["max_deviation"] = max_dev;
        comp_json["n_models"] = deviations.size();

        uncertainty_output["components"].push_back(comp_json);
    }

    // Save uncertainty results
    if (generate_output)
    {
        std::string output_filename = "json/model_uncertainties.json";
        std::ofstream output_file(output_filename);
        if (!output_file)
        {
            std::cerr << "Error: Could not open output file: " << output_filename << std::endl;
            return 1;
        }
        output_file << uncertainty_output.dump(2) << std::endl;
        output_file.close();

        std::cout << "\n========================================" << std::endl;
        std::cout << "Model uncertainties saved to: " << output_filename << std::endl;
        std::cout << "========================================" << std::endl;
    }

    /*
    # list of models
    list = [
        #"Default amplitude model",
        #"Alternative model 1 - Delta resonances with free mass and width",
        #"Alternative model 2 - K(700) Relativistic BW",
        #"Alternative model 3 - K(700) with free mass and width",
        #"Alternative model 4 - K(1430) Relativistic BW",
        #"Alternative model 5 - K(1430) with free mass and width",
        #"Alternative model 6 - Both K(700) and K(1430) Relativistic BW",
        #"Alternative model 7 - Both K(700) and K(1430) with free mass and width",
        #"Alternative model 8 - K(700) Relativistic BW with free mass and width",
        #"Alternative model 9 - Both K(700) and K(1430) Relativistic BW with free mass and width",
        #"Alternative model 10 - L(1800) resonance removed",
        #"Alternative model 11 - L(1890) resonance removed",
        #"Alternative model 12 - K(1430) m=1370 MeV, Γ=180 MeV",
        #"Alternative model 13 - K(1430) m=1370 MeV, Γ=360 MeV",
        #"Alternative model 14 - K(1430) m=1430 MeV, Γ=180 MeV",
        #"Alternative model 12 - K(1430) m=1370 MeV, Γ=180 MeV",
        #"Alternative model 15 - K(1430) m=1430 MeV, Γ=360 MeV",
        #"Alternative model 16 - Multiple K mass variations 1",
        #"Alternative model 17 - Multiple K mass variations 2",
        #"Alternative model 18 - Multiple K mass variations 3",
        #"Alternative model 19 - Multiple K mass variations 4",
        #"Alternative model 20 - L(1405) free Flatte widths",
        #"Alternative model 21 - L(1600) with free mass and width",
        "Alternative model 22 - L(1710) with free mass and width",
        #"Alternative model 23 - L(1800) contribution added with free mass and width",
        #"Alternative model 24 - L(1830) contribution added with free width",
        #"Alternative model 25 - L(1890) with free mass and width",
        #"Alternative model 26 - L(2000) with free mass and width",
        #"Alternative model 27 - L(2100) contribution added with PDG values",
        #"Alternative model 28 - L(2110) contribution added with PDG values",
        #"Alternative model 29 - S(1670) contribution added with PDG values",
        #"Alternative model 30 - S(1775) contribution added with PDG values",
        #"Alternative model 31 - Free radial parameter rXic"
    ]*/

    // Map model names to descriptions (matching LaTeX file order)
    std::map<std::string, std::string> model_descriptions = {
        {"model0", "Default amplitude model"},
        {"model1", "Delta resonances with free mass and width"},
        {"model2", "K(700) Relativistic BW"},
        {"model3", "K(700) with free mass and width"},
        {"model4", "K(1430) Relativistic BW"},
        {"model5", "K(1430) with free mass and width"},
        {"model6", "Both K(700) and K(1430) Relativistic BW"},
        {"model7", "Both K(700) and K(1430) with free mass and width"},
        {"model8", "K(700) Relativistic BW with free mass and width"},
        {"model9", "Both K(700) and K(1430) Relativistic BW with free mass and width"},
        {"model10", "L(1800) resonance removed"},
        {"model11", "L(1890) resonance removed"},
        {"model12", "K(1430) m=1370 MeV, Γ=180 MeV"},
        {"model13", "K(1430) m=1370 MeV, Γ=360 MeV"},
        {"model14", "K(1430) m=1430 MeV, Γ=180 MeV"},
        {"model15", "K(1430) m=1430 MeV, Γ=360 MeV"},
        {"model16", "Multiple K mass variations 1"},
        {"model17", "Multiple K mass variations 2"},
        {"model18", "Multiple K mass variations 3"},
        {"model19", "Multiple K mass variations 4"},
        {"model20", "L(1405) free Flatte widths"},
        {"model21", "L(1600) with free mass and width"},
        {"model22", "L(1710) with free mass and width"},
        {"model23", "L(1800) contribution added with free mass and width"},
        {"model24", "L(1830) contribution added with free width"},
        {"model25", "L(1890) with free mass and width"},
        {"model26", "L(2000) with free mass and width"},
        {"model27", "L(2100) contribution added with PDG values"},
        {"model28", "L(2110) contribution added with PDG values"},
        {"model29", "S(1670) contribution added with PDG values"},
        {"model30", "S(1775) contribution added with PDG values"},
        {"model31", "Free radial parameter rXic"}};

    // Generate LaTeX table with deviations
    if (generate_output)
    {
        std::string latex_filename = "json/model_uncertainties.tex";
        std::ofstream latex_file(latex_filename);
        if (!latex_file)
        {
            std::cerr << "Warning: Could not open LaTeX output file: " << latex_filename << std::endl;
        }
        else
        {
            std::cout << "\nGenerating LaTeX table..." << std::endl;

            // Build alignment string (one 'c' for each model except model0)
            int n_models = all_models.size() - 1; // Exclude model0
            std::string alignment = "";
            for (int i = 0; i < n_models; i++)
            {
                alignment += "c";
            }

            // Build header with model numbers
            std::string header = "";
            for (size_t i = 1; i < all_models.size(); i++)
            {
                if (i > 1)
                    header += " & ";
                header += "\\textbf{" + std::to_string(i) + "}";
            }

            // Start LaTeX array
            latex_file << "$$\n";
            latex_file << "\\begin{array}{l|" << alignment << "}\n";
            latex_file << "  \\textbf{Resonance} & " << header << " \\\\\n";
            latex_file << "  \\hline\n";

            // For each resonance, print deviations
            for (const auto &comp : reference_model.components)
            {
                const auto &deviations = component_deviations[comp.name];

                if (deviations.empty())
                    continue;

                // Find min and max
                double min_dev = *std::min_element(deviations.begin(), deviations.end());
                double max_dev = *std::max_element(deviations.begin(), deviations.end());

                // Print resonance name (use as-is, could be replaced with LaTeX names)
                latex_file << "  " << comp.name;

                // Print each deviation
                for (const auto &dev : deviations)
                {
                    char buf[32];
                    std::snprintf(buf, sizeof(buf), "%+.2f", dev);
                    std::string dev_str(buf);

                    // Color coding: blue for min, red for max
                    if (dev == min_dev)
                    {
                        latex_file << " & \\color{blue}{" << dev_str << "}";
                    }
                    else if (dev == max_dev)
                    {
                        latex_file << " & \\color{red}{" << dev_str << "}";
                    }
                    else
                    {
                        latex_file << " & " << dev_str;
                    }
                }
                latex_file << " \\\\\n";
            }

            // End LaTeX array
            latex_file << "\\end{array}\n";
            latex_file << "$$\n\n";

            // Add model descriptions as LaTeX comments
            latex_file << "Model descriptions:\n";
            for (size_t i = 1; i < all_models.size(); i++)
            {
                auto desc_it = model_descriptions.find(all_models[i].model_name);
                if (desc_it != model_descriptions.end())
                {
                    latex_file << "- **" << i << "**: " << desc_it->second << "\n";
                }
            }

            latex_file.close();

            std::cout << "LaTeX table saved to: " << latex_filename << std::endl;
        }
    }

    // Generate summary table with fit fractions and uncertainties
    if (generate_output)
    {
        std::string summary_filename = "json/fit_fractions_table.tex";
        std::ofstream summary_file(summary_filename);
        if (!summary_file)
        {
            std::cerr << "Warning: Could not open summary table file: " << summary_filename << std::endl;
        }
        else
        {
            std::cout << "Generating fit fractions summary table..." << std::endl;

            // LHCb reference values from Table 8
            // Format: {central_value, stat_unc, model_unc}
            std::map<std::string, std::tuple<double, double, double>> lhcb_values = {
                {"L(1405)", {3.3, 0.2, 1.5}},
                {"L(1520)", {2.64, 0.08, 0.11}},
                {"L(1600)", {2.0, 0.3, 1.4}},
                {"L(1670)", {3.03, 0.09, 0.17}},
                {"L(1690)", {1.55, 0.12, 0.40}},
                {"L(1710)", {2.3, 0.3, 1.8}},
                {"L(1800)", {1.48, 0.13, 0.58}},
                {"L(1810)", {1.33, 0.28, 0.96}},
                {"L(1820)", {0.82, 0.09, 0.14}},
                {"L(1830)", {0.20, 0.05, 0.10}},
                {"L(1890)", {0.19, 0.05, 0.17}},
                {"L(2000)", {7.4, 0.3, 1.1}},
                {"K(700)", {7.4, 0.4, 4.8}},
                {"K(892)", {28.61, 0.28, 0.82}},
                {"K(1430)", {15.6, 0.7, 7.1}},
                {"K2(1430)", {3.3, 0.2, 2.7}},
                {"D(1232)", {17.2, 0.4, 1.3}},
                {"D(1600)", {4.31, 0.27, 0.96}},
                {"D(1620)", {3.29, 0.21, 0.98}},
                {"D(1700)", {2.01, 0.17, 0.44}}};

            summary_file << "\\begin{array}{l|c|c}\n";
            summary_file << "\\textbf{Resonance} & \\textbf{Decay rate} & \\textbf{LHCb} \\\\\n";
            summary_file << "\\hline\n";

            for (const auto &comp : reference_model.components)
            {
                const auto &deviations = component_deviations[comp.name];

                if (deviations.empty())
                    continue;

                // Calculate reference percentage
                double reference_percentage = (comp.mean / reference_model.total_intensity_mean) * 100.0;
                double stat_error = (comp.stddev / reference_model.total_intensity_mean) * 100.0;

                // Calculate systematic uncertainties (min and max deviation)
                double min_dev = *std::min_element(deviations.begin(), deviations.end());
                double max_dev = *std::max_element(deviations.begin(), deviations.end());

                // Format the values
                char ff_default[32], ff_stat[32], ff_syst_min[32], ff_syst_max[32];
                std::snprintf(ff_default, sizeof(ff_default), "%.2f", reference_percentage);
                std::snprintf(ff_stat, sizeof(ff_stat), "%.2f", stat_error);
                std::snprintf(ff_syst_min, sizeof(ff_syst_min), "%+.2f", min_dev);
                std::snprintf(ff_syst_max, sizeof(ff_syst_max), "%+.2f", max_dev);

                // Write row: Resonance name & value ± stat_{syst_min}^{syst_max} & LHCb values
                summary_file << comp.name << " & ";
                summary_file << ff_default << " \\pm " << ff_stat;
                summary_file << "_{" << ff_syst_min << "}^{" << ff_syst_max << "} & ";

                // Add LHCb values if available
                auto lhcb_it = lhcb_values.find(comp.name);
                if (lhcb_it != lhcb_values.end())
                {
                    double lhcb_central = std::get<0>(lhcb_it->second);
                    double lhcb_stat = std::get<1>(lhcb_it->second);
                    double lhcb_model_unc = std::get<2>(lhcb_it->second);

                    // Format: value \pm stat \pm model_unc (matching LHCb paper format)
                    // Use ostringstream to avoid trailing zeros but keep all significant digits
                    std::ostringstream lhcb_stream;

                    // Format with automatic precision - removes trailing zeros
                    lhcb_stream << std::defaultfloat;
                    lhcb_stream << lhcb_central << " \\pm " << lhcb_stat << " \\pm " << lhcb_model_unc;

                    summary_file << lhcb_stream.str();
                }
                else
                {
                    std::cout << "  No LHCb value for: " << comp.name << std::endl;
                }

                summary_file << " \\\\[0.3em]\n";
            }

            summary_file << "\\end{array}\n";
            summary_file.close();

            std::cout << "Fit fractions summary table saved to: " << summary_filename << std::endl;
        }
    }

    return 0;
}
