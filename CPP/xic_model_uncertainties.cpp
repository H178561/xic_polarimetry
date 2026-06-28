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

bool showstat = false;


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
    // Load results from JSON file
    std::string input_filename = "json/component_intensities_results_newmodels_no29.json";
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

    // ========================================
    // Load statistical samples for statistical uncertainty
    // ========================================
    std::cout << "\n========================================" << std::endl;
    std::cout << "Loading Statistical Samples..." << std::endl;
    std::cout << "========================================" << std::endl;

    std::string stat_input_filename = "json/stat_json/component_intensities_results_stat.json";
    std::ifstream stat_input_file(stat_input_filename);

    std::map<std::string, double> statistical_uncertainties;

    if (!stat_input_file)
    {
        std::cerr << "Warning: Could not open " << stat_input_filename << std::endl;
        std::cerr << "Statistical uncertainties will not be calculated." << std::endl;
        std::cerr << "Run xic_component_intensities_stat to generate statistical samples." << std::endl;
    }
    else
    {
        json stat_data;
        try
        {
            stat_input_file >> stat_data;
            std::cout << "Loaded statistical samples from " << stat_input_filename << std::endl;

            // Parse all statistical samples
            std::vector<ModelData> stat_samples;
            for (auto &[key, value] : stat_data.items())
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

                stat_samples.push_back(model);
            }

            std::cout << "Number of statistical samples: " << stat_samples.size() << std::endl;

            // Calculate deviations from reference model for each sample
            std::map<std::string, std::vector<double>> stat_deviations;

            // Initialize
            for (const auto &comp : reference_model.components)
            {
                stat_deviations[comp.name] = std::vector<double>();
            }

            // Calculate deviations for each sample
            for (const auto &sample : stat_samples)
            {
                for (const auto &comp : sample.components)
                {
                    double sample_percentage = (comp.mean / sample.total_intensity_mean) * 100.0;
                    double reference_percentage = reference_components[comp.name];
                    double deviation = sample_percentage - reference_percentage;
                    stat_deviations[comp.name].push_back(deviation);
                }
            }

            // Calculate standard deviation as statistical uncertainty
            for (const auto &comp : reference_model.components)
            {
                const auto &deviations = stat_deviations[comp.name];

                if (deviations.empty())
                {
                    statistical_uncertainties[comp.name] = 0.0;
                    continue;
                }

                // Calculate mean deviation
                double mean_deviation = 0.0;
                for (const auto &dev : deviations)
                {
                    mean_deviation += dev;
                }
                mean_deviation /= deviations.size();

                // Calculate standard deviation
                double std_deviation = 0.0;
                for (const auto &dev : deviations)
                {
                    std_deviation += (dev - mean_deviation) * (dev - mean_deviation);
                }
                std_deviation = std::sqrt(std_deviation / (deviations.size() - 1)); // Sample std deviation

                statistical_uncertainties[comp.name] = std_deviation;

                std::cout << comp.name << ": Statistical uncertainty = " << std_deviation << " %" << std::endl;
            }

            std::cout << "Statistical uncertainties calculated successfully." << std::endl;
        }
        catch (const std::exception &e)
        {
            std::cerr << "Warning: Error parsing statistical samples JSON: " << e.what() << std::endl;
            std::cerr << "Statistical uncertainties will not be calculated." << std::endl;
        }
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

        double reference_percentage = reference_components[comp.name];
        double stat_error = (reference_model.components[0].stddev / reference_model.total_intensity_mean) * 100.0;

        std::cout << comp.name << ":" << std::endl;
        std::cout << "  Reference (model0): " << reference_percentage << " %" << std::endl;
        std::cout << "  Mean deviation: " << mean_deviation << " %" << std::endl;
        std::cout << "  Maximum absolute deviation (model uncertainty): " << max_abs_deviation << " %" << std::endl;
        if (statistical_uncertainties.find(comp.name) != statistical_uncertainties.end())
        {
            std::cout << "  Statistical uncertainty: " << statistical_uncertainties[comp.name] << " %" << std::endl;
        }
        std::cout << "  RMS deviation: " << rms_deviation << " %" << std::endl;
        std::cout << "  Range: [" << min_dev << ", " << max_dev << "] %" << std::endl;
        std::cout << "  Number of models: " << deviations.size() << std::endl;

        // Store in JSON
        json comp_json;
        comp_json["name"] = comp.name;
        comp_json["reference_percentage"] = reference_percentage;
        comp_json["mean_deviation"] = mean_deviation;
        comp_json["max_abs_deviation"] = max_abs_deviation;
        comp_json["rms_deviation"] = rms_deviation;
        comp_json["min_deviation"] = min_dev;
        comp_json["max_deviation"] = max_dev;
        comp_json["n_models"] = deviations.size();

        // Add statistical uncertainty if available
        if (statistical_uncertainties.find(comp.name) != statistical_uncertainties.end())
        {
            comp_json["statistical_uncertainty"] = statistical_uncertainties[comp.name];
        }
        else
        {
            comp_json["statistical_uncertainty"] = 0.0;
        }

        uncertainty_output["components"].push_back(comp_json);
    }

    // Save uncertainty results
    std::string output_filename = "json/model_uncertainties_new_no29.json";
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

    // Function to convert resonance names to LaTeX format
    auto format_resonance_name = [](const std::string &name) -> std::string
    {
        // D resonances -> Delta
        if (name.find("D(") == 0)
        {
            std::string number = name.substr(2, name.find(")") - 2);
            return "$\\Delta(" + number + ")$";
        }
        // K resonances -> K* (remove the star from the name)
        else if (name.find("K(") == 0)
        {
            std::string number = name.substr(2, name.find(")") - 2);
            return "$K^*(" + number + ")$";
        }
        // K2 resonances -> K_2
        else if (name.find("K2(") == 0)
        {
            std::string number = name.substr(3, name.find(")") - 3);
            return "$K_2(" + number + ")$";
        }
        // L resonances -> Lambda
        else if (name.find("L(") == 0)
        {
            std::string number = name.substr(2, name.find(")") - 2);
            return "$\\Lambda(" + number + ")$";
        }
        // S resonances -> Sigma
        else if (name.find("S(") == 0)
        {
            std::string number = name.substr(2, name.find(")") - 2);
            return "$\\Sigma(" + number + ")$";
        }
        // Default: return as is
        return name;
    };

    // Generate LaTeX table with deviations
    std::string latex_filename = "json/model_uncertainties_new_no29.tex";
    std::ofstream latex_file(latex_filename);
    if (!latex_file)
    {
        std::cerr << "Warning: Could not open LaTeX output file: " << latex_filename << std::endl;
    }
    else
    {
        std::cout << "\nGenerating LaTeX table..." << std::endl;

        // ========================================
        // TABLE 1: Resonances in rows, ALL Models (1-31) in columns
        // ========================================

        int n_models_total = all_models.size() - 1; // Exclude model0

        // Build alignment string for all models
        std::string alignment_all = "";
        for (int i = 0; i < n_models_total; i++)
        {
            alignment_all += "c";
        }

        // Build header with all model numbers
        std::string header_all = "";
        for (size_t i = 1; i < all_models.size(); i++)
        {
            if (i > 1)
                header_all += " & ";
            header_all += "\\textbf{" + std::to_string(i) + "}";
        }

        // Start LaTeX table 1 (All models)
        latex_file << "\\begin{table}[htbp]\n";
        latex_file << "  \\centering\n";
        latex_file << "  \\caption{Deviations of component decay rates (\\%) from the default model (model 0) for all alternative amplitude models. Each row shows the deviations for one resonance across all models.}\n";
        latex_file << "  \\label{tab:model_deviations}\n";
        latex_file << "  \\begin{tabular}{l|" << alignment_all << "}\n";
        latex_file << "    \\hline\\hline\n";
        latex_file << "    \\textbf{Resonance} & " << header_all << " \\\\\n";
        latex_file << "    \\hline\n";

        // For each component (resonance), print row with all model deviations
        for (const auto &comp : reference_model.components)
        {
            const auto &deviations = component_deviations[comp.name];

            if (deviations.empty())
                continue;

            // Print resonance name with LaTeX formatting
            latex_file << "    " << format_resonance_name(comp.name);

            // Find min and max for this component across all models
            double min_dev = *std::min_element(deviations.begin(), deviations.end());
            double max_dev = *std::max_element(deviations.begin(), deviations.end());

            // For each model, print the deviation
            for (size_t model_idx = 0; model_idx < deviations.size(); model_idx++)
            {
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
        // TABLE 1a: Resonances in rows, Models 1-15 in columns (SPLIT VERSION)
        // ========================================

        // Determine split point (models 1-15)
        int split_point = 15; // Models 1-15 in first table, 16+ in second
        int n_models_part1 = std::min(split_point, (int)(all_models.size() - 1));

        // Build alignment string for first part
        std::string alignment1 = "";
        for (int i = 0; i < n_models_part1; i++)
        {
            alignment1 += "c";
        }

        // Build header with model numbers 1-15
        std::string header1 = "";
        for (int i = 1; i <= n_models_part1; i++)
        {
            if (i > 1)
                header1 += " & ";
            header1 += "\\textbf{" + std::to_string(i) + "}";
        }

        // Start LaTeX table 1a (Models 1-15)
        latex_file << "\\begin{table}[htbp]\n";
        latex_file << "  \\centering\n";
        latex_file << "  \\caption{Deviations of component decay rates (\\%) from the default model (model 0) for alternative amplitude models 1--15. Each row shows the deviations for one resonance across models 1--15.}\n";
        latex_file << "  \\label{tab:model_deviations_part1}\n";
        latex_file << "  \\begin{tabular}{l|" << alignment1 << "}\n";
        latex_file << "    \\hline\\hline\n";
        latex_file << "    \\textbf{Resonance} & " << header1 << " \\\\\n";
        latex_file << "    \\hline\n";

        // For each component (resonance), print row with models 1-15
        for (const auto &comp : reference_model.components)
        {
            const auto &deviations = component_deviations[comp.name];

            if (deviations.empty())
                continue;

            // Print resonance name with LaTeX formatting
            latex_file << "    " << format_resonance_name(comp.name);

            // Find min and max for this component across all models
            double min_dev = *std::min_element(deviations.begin(), deviations.end());
            double max_dev = *std::max_element(deviations.begin(), deviations.end());

            // For each model 1-15, print the deviation
            for (int model_idx = 0; model_idx < n_models_part1 && model_idx < (int)deviations.size(); model_idx++)
            {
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

        // End LaTeX table 1a
        latex_file << "    \\hline\\hline\n";
        latex_file << "  \\end{tabular}\n";
        latex_file << "\\end{table}\n\n";

        // ========================================
        // TABLE 1b: Resonances in rows, Models 16+ in columns
        // ========================================

        if ((int)all_models.size() > split_point + 1) // If there are models beyond 15
        {
            int n_models_part2 = all_models.size() - 1 - split_point;

            // Build alignment string for second part
            std::string alignment2 = "";
            for (int i = 0; i < n_models_part2; i++)
            {
                alignment2 += "c";
            }

            // Build header with model numbers 16+
            std::string header2 = "";
            for (int i = split_point + 1; i < (int)all_models.size(); i++)
            {
                if (i > split_point + 1)
                    header2 += " & ";
                header2 += "\\textbf{" + std::to_string(i) + "}";
            }

            // Start LaTeX table 1b (Models 16+)
            latex_file << "\\begin{table}[htbp]\n";
            latex_file << "  \\centering\n";
            latex_file << "  \\caption{Deviations of component decay rates (\\%) from the default model (model 0) for alternative amplitude models 16--" << (all_models.size() - 1) << ". Each row shows the deviations for one resonance across models 16--" << (all_models.size() - 1) << ".}\n";
            latex_file << "  \\label{tab:model_deviations_part2}\n";
            latex_file << "  \\begin{tabular}{l|" << alignment2 << "}\n";
            latex_file << "    \\hline\\hline\n";
            latex_file << "    \\textbf{Resonance} & " << header2 << " \\\\\n";
            latex_file << "    \\hline\n";

            // For each component (resonance), print row with models 16+
            for (const auto &comp : reference_model.components)
            {
                const auto &deviations = component_deviations[comp.name];

                if (deviations.empty())
                    continue;

                // Print resonance name with LaTeX formatting
                latex_file << "    " << format_resonance_name(comp.name);

                // Find min and max for this component across all models
                double min_dev = *std::min_element(deviations.begin(), deviations.end());
                double max_dev = *std::max_element(deviations.begin(), deviations.end());

                // For each model 16+, print the deviation
                for (int model_idx = split_point; model_idx < (int)deviations.size(); model_idx++)
                {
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

            // End LaTeX table 1b
            latex_file << "    \\hline\\hline\n";
            latex_file << "  \\end{tabular}\n";
            latex_file << "\\end{table}\n\n";
        }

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
        latex_file << "  \\caption{Deviations of component decay rates (\\%) from the default model (model 0) for all alternative amplitude models (transposed view). Each row shows the deviations for one model across all resonances.}\n";
        latex_file << "  \\label{tab:model_deviations_transposed}\n";
        latex_file << "  \\begin{tabular}{r|" << alignment2 << "}\n";
        latex_file << "    \\hline\\hline\n";
        latex_file << "    \\textbf{Model} & " << header2 << " \\\\\n";
        latex_file << "    \\hline\n";

        // For each model (excluding model0), print row with all component deviations
        for (size_t model_idx = 1; model_idx < all_models.size(); model_idx++)
        {
            // Print model number
            latex_file << "    \\textbf{" << model_idx << "}";

            // For each component, print the deviation for this model
            for (const auto &comp : reference_model.components)
            {
                const auto &deviations = component_deviations[comp.name];

                if (deviations.empty() || model_idx - 1 >= deviations.size())
                {
                    latex_file << " & ---";
                    continue;
                }

                double dev = deviations[model_idx - 1];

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

        // Add model descriptions as comments
        latex_file << "% Model descriptions:\n";
        for (size_t i = 1; i < all_models.size(); i++)
        {
            auto desc_it = model_descriptions.find(all_models[i].model_name);
            if (desc_it != model_descriptions.end())
            {
                latex_file << "% - " << i << ": " << desc_it->second << "\n";
            }
        }

        latex_file.close();

        std::cout << "LaTeX table saved to: " << latex_filename << std::endl;
    }

    // Generate model descriptions table
    std::string descriptions_filename = "json/model_descriptions_new_no29.tex";
    std::ofstream descriptions_file(descriptions_filename);
    if (!descriptions_file)
    {
        std::cerr << "Warning: Could not open model descriptions file: " << descriptions_filename << std::endl;
    }
    else
    {
        std::cout << "Generating model descriptions table..." << std::endl;

        descriptions_file << "\\begin{table}[htbp]\n";
        descriptions_file << "  \\centering\n";
        descriptions_file << "  \\caption{Descriptions of alternative amplitude models used for systematic uncertainty estimation.}\n";
        descriptions_file << "  \\label{tab:model_descriptions}\n";
        descriptions_file << "  \\begin{tabular}{cl}\n";
        descriptions_file << "    \\hline\\hline\n";
        descriptions_file << "    \\textbf{Model} & \\textbf{Description} \\\\\n";
        descriptions_file << "    \\hline\n";

        // Model 0 (reference)
        descriptions_file << "    \\textbf{0} & Default amplitude model \\\\\n";

        // All other models
        for (size_t i = 1; i < all_models.size(); i++)
        {
            auto desc_it = model_descriptions.find(all_models[i].model_name);
            if (desc_it != model_descriptions.end())
            {
                descriptions_file << "    \\textbf{" << i << "} & " << desc_it->second << " \\\\\n";
            }
        }

        descriptions_file << "    \\hline\\hline\n";
        descriptions_file << "  \\end{tabular}\n";
        descriptions_file << "\\end{table}\n";

        descriptions_file.close();

        std::cout << "Model descriptions table saved to: " << descriptions_filename << std::endl;
    }

    // Generate summary table with fit fractions and uncertainties
    std::string summary_filename = "json/fit_fractions_table_new_no29.tex";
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

        summary_file << "\\begin{table}[htbp]\n";
        summary_file << "  \\centering\n";
        summary_file << "  \\caption{Fit fractions (decay rates in \\%) for resonances in the default model (model 0) compared with LHCb measurements. Statistical uncertainties are shown after $\\pm$, while systematic uncertainties from model variations are shown as subscripts/superscripts.}\n";
        summary_file << "  \\label{tab:fit_fractions}\n";
        summary_file << "  \\begin{tabular}{lcc}\n";
        summary_file << "    \\hline\\hline\n";
        summary_file << "    \\textbf{Resonance} & \\textbf{Decay rate} & \\textbf{LHCb} \\\\\n";
        summary_file << "    \\hline \n";

        for (const auto &comp : reference_model.components)
        {
            const auto &deviations = component_deviations[comp.name];

            if (deviations.empty())
                continue;

            // Calculate reference percentage
            double reference_percentage = (comp.mean / reference_model.total_intensity_mean) * 100.0;

            // Use statistical uncertainty if available, otherwise use fit stddev
            double stat_error;
            if (statistical_uncertainties.find(comp.name) != statistical_uncertainties.end() &&
                statistical_uncertainties[comp.name] > 0.0)
            {
                stat_error = statistical_uncertainties[comp.name];
            }
            else
            {
                stat_error = (comp.stddev / reference_model.total_intensity_mean) * 100.0;
            }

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
            summary_file << "    " << format_resonance_name(comp.name) << " & ";
            summary_file << ff_default << " $\\pm$ $";
            if(showstat) summary_file << ff_stat;
            summary_file << "_{" << ff_syst_min << "}^{" << ff_syst_max << "}$ & ";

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
                lhcb_stream << lhcb_central << " $\\pm$ " << lhcb_stat << " $\\pm$ " << lhcb_model_unc;

                summary_file << lhcb_stream.str();
            }
            else
            {
                std::cout << "  No LHCb value for: " << comp.name << std::endl;
            }

            summary_file << " \\\\  \n";
        }

        summary_file << "    \\hline\\hline\n";
        summary_file << "  \\end{tabular}\n";
        summary_file << "\\end{table}\n";
        summary_file.close();

        std::cout << "Fit fractions summary table saved to: " << summary_filename << std::endl;
    }

    return 0;
}
