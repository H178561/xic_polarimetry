#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <map>
#include <algorithm>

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

    // Sort models by name to ensure model0 is first
    std::sort(all_models.begin(), all_models.end(),
              [](const ModelData &a, const ModelData &b)
              {
                  return a.model_name < b.model_name;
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

        double reference_percentage = reference_components[comp.name];
        double stat_error = (reference_model.components[0].stddev / reference_model.total_intensity_mean) * 100.0;

        std::cout << comp.name << ":" << std::endl;
        std::cout << "  Reference (model0): " << reference_percentage << " %" << std::endl;
        std::cout << "  Mean deviation: " << mean_deviation << " %" << std::endl;
        std::cout << "  Maximum absolute deviation (model uncertainty): " << max_abs_deviation << " %" << std::endl;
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

        uncertainty_output["components"].push_back(comp_json);
    }

    // Save uncertainty results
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

    return 0;
}
