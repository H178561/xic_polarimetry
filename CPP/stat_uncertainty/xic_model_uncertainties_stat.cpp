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
    // Load statistical results from model samples
    std::string input_filename = "json/stat_json/component_intensities_results_stat.json";
    std::ifstream input_file(input_filename);

    if (!input_file)
    {
        std::cerr << "Error: Could not open " << input_filename << std::endl;
        std::cerr << "Please run xic_component_intensities_stat first!" << std::endl;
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

    // Parse all model samples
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

    // Sort models by numeric value (model_sample_1, model_sample_2, ...)
    std::sort(all_models.begin(), all_models.end(),
              [](const ModelData &a, const ModelData &b)
              {
                  // Extract number from "model_sample_X" string
                  size_t pos_a = a.model_name.find_last_of('_');
                  size_t pos_b = b.model_name.find_last_of('_');
                  int num_a = std::stoi(a.model_name.substr(pos_a + 1));
                  int num_b = std::stoi(b.model_name.substr(pos_b + 1));
                  return num_a < num_b;
              });

    if (all_models.empty())
    {
        std::cerr << "Error: No models found in data!" << std::endl;
        return 1;
    }

    // Load reference model from the original model0.json
    std::string reference_filename = "json/component_intensities_results.json";
    std::ifstream reference_file(reference_filename);

    if (!reference_file)
    {
        std::cerr << "Error: Could not open reference file: " << reference_filename << std::endl;
        std::cerr << "Please run xic_component_intensities for the reference model first!" << std::endl;
        return 1;
    }

    json reference_data;
    try
    {
        reference_file >> reference_data;
    }
    catch (const std::exception &e)
    {
        std::cerr << "Error parsing reference JSON: " << e.what() << std::endl;
        return 1;
    }

    // Extract model0 as reference
    if (reference_data.find("model0") == reference_data.end())
    {
        std::cerr << "Error: model0 not found in reference data!" << std::endl;
        return 1;
    }

    ModelData reference_model;
    auto &ref_value = reference_data["model0"];
    reference_model.model_name = ref_value["model_name"];
    reference_model.total_intensity_mean = ref_value["total_intensity_mean"];
    reference_model.total_intensity_stddev = ref_value["total_intensity_stddev"];

    for (const auto &comp : ref_value["components"])
    {
        ComponentData comp_data;
        comp_data.name = comp["name"];
        comp_data.mean = comp["mean"];
        comp_data.stddev = comp["stddev"];
        comp_data.n_points = comp["n_points"];
        reference_model.components.push_back(comp_data);
    }

    std::cout << "\nReference Model: " << reference_model.model_name << std::endl;
    std::cout << "Number of statistical samples: " << all_models.size() << std::endl;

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

    // Calculate statistical uncertainties
    std::cout << "\n========================================" << std::endl;
    std::cout << "Statistical Uncertainties (Deviation from reference model0):" << std::endl;
    std::cout << "========================================" << std::endl;

    // For each component, calculate statistics across all model samples
    std::map<std::string, std::vector<double>> component_deviations;

    // Initialize
    for (const auto &comp : reference_model.components)
    {
        component_deviations[comp.name] = std::vector<double>();
    }

    // Calculate deviations for each model sample (all samples)
    for (size_t i = 0; i < all_models.size(); i++)
    {
        const auto &model = all_models[i];

        if (i % 10 == 0)
        {
            std::cout << "Processing sample " << (i + 1) << " / " << all_models.size() << std::endl;
        }

        for (const auto &comp : model.components)
        {
            if (reference_components.find(comp.name) != reference_components.end())
            {
                double percentage = (comp.mean / model.total_intensity_mean) * 100.0;
                double reference_percentage = reference_components[comp.name];
                double deviation = percentage - reference_percentage;

                component_deviations[comp.name].push_back(deviation);
            }
        }
    }

    // Calculate statistical uncertainty (standard deviation of deviations)
    std::cout << "\n========================================" << std::endl;
    std::cout << "Statistical Uncertainty Summary (Standard Deviation):" << std::endl;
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

        double reference_percentage = reference_components[comp.name];
        double stat_error = (reference_model.components[0].stddev / reference_model.total_intensity_mean) * 100.0;

        // Calculate standard deviation as statistical uncertainty
        double std_deviation = 0.0;
        for (const auto &dev : deviations)
        {
            std_deviation += (dev - mean_deviation) * (dev - mean_deviation);
        }
        std_deviation = std::sqrt(std_deviation / (deviations.size() - 1)); // Sample std deviation

        std::cout << comp.name << ":" << std::endl;
        std::cout << "  Reference (model0): " << reference_percentage << " %" << std::endl;
        std::cout << "  Mean deviation: " << mean_deviation << " %" << std::endl;
        std::cout << "  Statistical uncertainty (std dev): " << std_deviation << " %" << std::endl;
        std::cout << "  RMS deviation: " << rms_deviation << " %" << std::endl;
        std::cout << "  Range: [" << min_dev << ", " << max_dev << "] %" << std::endl;
        std::cout << "  Number of samples: " << deviations.size() << std::endl;

        // Store in JSON
        json comp_json;
        comp_json["name"] = comp.name;
        comp_json["reference_percentage"] = reference_percentage;
        comp_json["mean_deviation"] = mean_deviation;
        comp_json["statistical_uncertainty"] = std_deviation;
        comp_json["max_abs_deviation"] = max_abs_deviation;
        comp_json["rms_deviation"] = rms_deviation;
        comp_json["min_deviation"] = min_dev;
        comp_json["max_deviation"] = max_dev;
        comp_json["n_samples"] = deviations.size();

        uncertainty_output["components"].push_back(comp_json);
    }

    // Save statistical uncertainty results
    std::string output_filename = "json/stat_json/statistical_uncertainties.json";
    std::ofstream output_file(output_filename);
    if (!output_file)
    {
        std::cerr << "Error: Could not open output file: " << output_filename << std::endl;
        return 1;
    }
    output_file << uncertainty_output.dump(2) << std::endl;
    output_file.close();

    std::cout << "\n========================================" << std::endl;
    std::cout << "Statistical uncertainties saved to: " << output_filename << std::endl;
    std::cout << "========================================" << std::endl;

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

    // Generate LaTeX table with statistical uncertainties
    std::string latex_filename = "json/stat_json/statistical_uncertainties.tex";
    std::ofstream latex_file(latex_filename);
    if (!latex_file)
    {
        std::cerr << "Warning: Could not open LaTeX output file: " << latex_filename << std::endl;
    }
    else
    {
        std::cout << "\nGenerating LaTeX table for statistical uncertainties..." << std::endl;

        // ========================================
        // TABLE 1: Resonances in rows, Models in columns (show every 10th sample)
        // ========================================

        // Show only every 10th sample to keep table size manageable
        std::vector<size_t> selected_samples;
        for (size_t i = 0; i < all_models.size(); i += 10)
        {
            selected_samples.push_back(i);
        }
        // Make sure we include the last sample
        if (selected_samples.back() != all_models.size() - 1)
        {
            selected_samples.push_back(all_models.size() - 1);
        }

        // Build alignment string (one 'c' for each selected sample)
        std::string alignment = "";
        for (size_t i = 0; i < selected_samples.size(); i++)
        {
            alignment += "c";
        }

        // Build header with sample numbers
        std::string header = "";
        for (size_t idx = 0; idx < selected_samples.size(); idx++)
        {
            if (idx > 0)
                header += " & ";
            header += "\\textbf{" + std::to_string(selected_samples[idx] + 1) + "}";
        }

        // Start LaTeX table 1
        latex_file << "\\begin{table}[htbp]\n";
        latex_file << "  \\centering\n";
        latex_file << "  \\caption{Deviations of component decay rates (\\%) from the reference model (model 0) for all statistical model samples. Each row shows the deviations for one resonance across model samples (showing every 10th sample).}\n";
        latex_file << "  \\label{tab:statistical_deviations}\n";
        latex_file << "  \\begin{tabular}{l|" << alignment << "}\n";
        latex_file << "    \\hline\\hline\n";
        latex_file << "    \\textbf{Resonance} & " << header << " \\\\\n";
        latex_file << "    \\hline\n";

        // For each component (resonance), print row with selected sample deviations
        for (const auto &comp : reference_model.components)
        {
            const auto &deviations = component_deviations[comp.name];

            if (deviations.empty())
                continue;

            // Print resonance name
            latex_file << "    \\textbf{" << comp.name << "}";

            // Find min and max for this component across all models
            double min_dev = *std::min_element(deviations.begin(), deviations.end());
            double max_dev = *std::max_element(deviations.begin(), deviations.end());

            // For each selected sample, print the deviation
            for (size_t idx = 0; idx < selected_samples.size(); idx++)
            {
                size_t model_idx = selected_samples[idx];
                double dev = deviations[model_idx];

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

        // End LaTeX table 1
        latex_file << "    \\hline\\hline\n";
        latex_file << "  \\end{tabular}\n";
        latex_file << "\\end{table}\n\n";

        // ========================================
        // TABLE 2: Models in rows, Resonances in columns (transposed)
        // ========================================

        // Build alignment string (one 'c' for each component/resonance)
        int n_components = reference_model.components.size();
        std::string alignment2 = "";
        for (int i = 0; i < n_components; i++)
        {
            alignment2 += "c";
        }

        // Build header with resonance names
        std::string header2 = "";
        for (size_t i = 0; i < reference_model.components.size(); i++)
        {
            if (i > 0)
                header2 += " & ";
            header2 += "\\textbf{" + reference_model.components[i].name + "}";
        }

        // Start LaTeX table 2
        latex_file << "\\begin{table}[htbp]\n";
        latex_file << "  \\centering\n";
        latex_file << "  \\caption{Deviations of component decay rates (\\%) from the reference model (model 0) for statistical model samples (transposed view, showing every 10th sample). Each row shows the deviations for one sample across all resonances.}\n";
        latex_file << "  \\label{tab:statistical_deviations_transposed}\n";
        latex_file << "  \\begin{tabular}{r|" << alignment2 << "}\n";
        latex_file << "    \\hline\\hline\n";
        latex_file << "    \\textbf{Sample} & " << header2 << " \\\\\n";
        latex_file << "    \\hline\n";

        // For each selected sample, print row with all component deviations
        for (size_t idx = 0; idx < selected_samples.size(); idx++)
        {
            size_t model_idx = selected_samples[idx];
            
            // Print sample number (1-indexed)
            latex_file << "    \\textbf{" << (model_idx + 1) << "}";

            // For each component, print the deviation for this sample
            for (const auto &comp : reference_model.components)
            {
                const auto &deviations = component_deviations[comp.name];

                if (deviations.empty() || model_idx >= deviations.size())
                {
                    latex_file << " & ---";
                    continue;
                }

                double dev = deviations[model_idx];

                // Find min and max for this component across all models
                double min_dev = *std::min_element(deviations.begin(), deviations.end());
                double max_dev = *std::max_element(deviations.begin(), deviations.end());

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

        // End LaTeX table 2
        latex_file << "    \\hline\\hline\n";
        latex_file << "  \\end{tabular}\n";
        latex_file << "\\end{table}\n\n";

        // Add note about statistical samples
        latex_file << "% Statistical uncertainty analysis based on " << all_models.size() << " model samples\n";
        latex_file << "% Tables show every 10th sample for readability\n";
        latex_file << "% Reference model: model0 from json/component_intensities_results.json\n";

        latex_file.close();

        std::cout << "LaTeX table saved to: " << latex_filename << std::endl;
    }

    // Generate summary table with statistical uncertainties
    std::string summary_filename = "json/stat_json/statistical_uncertainties_table.tex";
    std::ofstream summary_file(summary_filename);
    if (!summary_file)
    {
        std::cerr << "Warning: Could not open summary table file: " << summary_filename << std::endl;
    }
    else
    {
        std::cout << "Generating statistical uncertainties summary table..." << std::endl;

        summary_file << "\\begin{table}[htbp]\n";
        summary_file << "  \\centering\n";
        summary_file << "  \\caption{Statistical uncertainties of component decay rates (\\%) calculated from " 
                     << all_models.size() << " model samples. The reference values are from model 0, "
                     << "and the statistical uncertainty is the standard deviation of deviations across all samples.}\n";
        summary_file << "  \\label{tab:statistical_uncertainties}\n";
        summary_file << "  \\begin{tabular}{lcc}\n";
        summary_file << "    \\hline\\hline\n";
        summary_file << "    \\textbf{Resonance} & \\textbf{Reference [\\%]} & \\textbf{Statistical Unc. [\\%]} \\\\\n";
        summary_file << "    \\hline\n";

        for (const auto &comp : reference_model.components)
        {
            const auto &deviations = component_deviations[comp.name];

            if (deviations.empty())
                continue;

            // Calculate reference percentage
            double reference_percentage = (comp.mean / reference_model.total_intensity_mean) * 100.0;

            // Calculate mean deviation
            double mean_deviation = 0.0;
            for (const auto &dev : deviations)
            {
                mean_deviation += dev;
            }
            mean_deviation /= deviations.size();

            // Calculate standard deviation as statistical uncertainty
            double std_deviation = 0.0;
            for (const auto &dev : deviations)
            {
                std_deviation += (dev - mean_deviation) * (dev - mean_deviation);
            }
            std_deviation = std::sqrt(std_deviation / (deviations.size() - 1)); // Sample std deviation

            // Format the values
            char ref_str[32], stat_unc_str[32];
            std::snprintf(ref_str, sizeof(ref_str), "%.2f", reference_percentage);
            std::snprintf(stat_unc_str, sizeof(stat_unc_str), "%.2f", std_deviation);

            // Write row: Resonance name & reference value & statistical uncertainty
            summary_file << "    " << comp.name << " & ";
            summary_file << ref_str << " & ";
            summary_file << stat_unc_str << " \\\\\n";
        }

        summary_file << "    \\hline\\hline\n";
        summary_file << "  \\end{tabular}\n";
        summary_file << "\\end{table}\n";
        summary_file.close();

        std::cout << "Statistical uncertainties summary table saved to: " << summary_filename << std::endl;
    }

    return 0;
}
