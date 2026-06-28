#include "EvtGenModels/EvtThreeBodyDecays.hh"
#include "ThreeBodyAmplitudeModel.hh"

#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <unistd.h>
#include <cmath>
#include <numeric>
#include <map>
#include <set>
#include <vector>
#include <algorithm>
#include <random>

using json = nlohmann::json;

inline double lambda(double x, double y, double z)
{
    return x * x + y * y + z * z - 2 * x * y - 2 * x * z - 2 * y * z;
}

inline double tensor_norm_sum(const Tensor4Dcomp &amp)
{
    double sum = 0.0;
    for (size_t i = 0; i < amp.size(); ++i)
    {
        for (size_t j = 0; j < amp[i].size(); ++j)
        {
            for (size_t k = 0; k < amp[i][j].size(); ++k)
            {
                for (size_t z = 0; z < amp[i][j][k].size(); ++z)
                {
                    sum += std::norm(amp[i][j][k][z]);
                }
            }
        }
    }
    return sum;
}

// Structure to store component intensity results
struct ComponentIntensityResult
{
    std::string name;
    double mean;
    double stddev;
    int n_points;
};

// Structure to store all results for one model
struct ModelResults
{
    std::string model_name;
    double total_intensity_mean;
    double total_intensity_stddev;
    std::vector<ComponentIntensityResult> components;
};

int main(int argc, char const *argv[])
{
    std::vector<std::string> models = {
      "model0",
        "model1", "model2", "model3", "model4", "model5", "model6", "model7", "model8", "model9",
        "model10", "model11", "model12", "model13", "model14", "model15", "model16", "model17", "model18", "model19",
        "model20", "model21", "model22", "model23",
        "model24", "model25", "model26", "model27", "model28", //"model29",
        "model30", "model31"};

    std::vector<ModelResults> all_model_results;

    std::vector<std::string> modelnew = {"00", "01","02","03","04","05","06","07",
    "08","09","10","11","12","13","14","15",
    "16","17","18","19","20","21","22","23",
    "24","25","26","27","28","29","30","31"
};
    
    for (const auto &modelname : models)
    {
        std::cout << "\n========================================" << std::endl;
        std::cout << "Processing model: " << modelname << std::endl;
        std::cout << "========================================" << std::endl;

        std::string jsonFilePath = "/home/hvdsmagt/Julia/polarimetry/CPP/json/json_new/models/" + modelname + ".json";

        // JSON-Datei laden
        std::ifstream file(jsonFilePath);

        if (!file)
        {
            char buf[256];
            std::cerr << "Error opening file: " << jsonFilePath << std::endl;
            std::cerr << "Current working directory: " << getcwd(buf, sizeof(buf)) << std::endl;
            continue;
        }

        json decayData;
        try
        {
            file >> decayData;
        }
        catch (const std::exception &e)
        {
            std::cerr << "Error parsing JSON file: " << e.what() << std::endl;
            continue;
        }

        EvtThreeBodyDecays decayer;
        auto model = decayer.createDecayModel(decayData, false);


        std::cout << "Decay model created successfully." << std::endl;

        // Extract decay description
        nlohmann::json decDescription;
        for (const auto &dist : decayData["distributions"])
        {
            if (dist["name"] == "default_model")
            {
                decDescription = dist["decay_description"];
                break;
            }
        }

        // testing point sigma1 = 1.4, sigma2 = 3.2, sigma3 = 2.6342792752122977
        MandelstamTuple test_point = {1.4, 3.2, 2.6342792752122977};
        MandelstamTuple test_point_swapped = {3.2, 1.4, 2.6342792752122977};
        MandelstamTuple test_point_alt = {2.6342792752122977, 1.4, 3.2};

        const std::array<MandelstamTuple, 3> probe_points = {test_point, test_point_swapped, test_point_alt};
        std::cout << "\nMandelstam ordering diagnostics:" << std::endl;
        for (size_t p = 0; p < probe_points.size(); ++p)
        {
            const auto &pt = probe_points[p];
            double test_intensity = model->intensity(pt, 1);
            Tensor4Dcomp test_amplitudes = model->amplitude4d(pt, 1);
            double amp_norm = tensor_norm_sum(test_amplitudes);

            std::cout << "  Probe " << p
                      << " at (" << pt[0] << ", " << pt[1] << ", " << pt[2] << ")"
                      << " -> intensity=" << test_intensity
                      << ", tensor_norm_sum=" << amp_norm << std::endl;
        }

        double test_intensity = model->intensity(test_point, 1);
        Tensor4Dcomp test_amplitudes = model->amplitude4d(test_point, 1);
        // Component intensities at test point - group by unique names
        const auto &resonance_names_test = model->names();
        auto component_intensities_test = model->component_intensities(test_point, 1);

        // Group by unique names (like Julia does)
        std::map<std::string, double> grouped_intensities;
        for (size_t i = 0; i < resonance_names_test.size(); ++i)
        {
            if (i < component_intensities_test.size())
            {
                grouped_intensities[resonance_names_test[i]] += component_intensities_test[i];
            }
        }

        // Print grouped results (sorted by name like Julia)
        std::cout << "\nComponent intensities at test point (grouped by name):" << std::endl;
        std::cout << std::string(50, '-') << std::endl;
        std::printf("%-25s | %20s\n", "Resonance", "Intensity");
        std::cout << std::string(50, '-') << std::endl;

        double intensitysum = 0.0;
        for (const auto &entry : grouped_intensities)
        {
            std::printf("%-25s | %20.6f\n", entry.first.c_str(), entry.second);
            intensitysum += entry.second;
        }

        std::cout << std::string(50, '-') << std::endl;
        std::printf("%-25s | %20.6f\n", "Total", intensitysum);
        std::cout << std::string(50, '-') << std::endl;

        auto final_state = decDescription["kinematics"]["final_state"];
        auto initial_state = decDescription["kinematics"]["initial_state"];

        double mParent = initial_state["mass"];
        double mDaug1 = final_state[0]["mass"];
        double mDaug2 = final_state[1]["mass"];
        double mDaug3 = final_state[2]["mass"];

        std::cout << "Masses: mParent = " << mParent
                  << ", mDaug1 = " << mDaug1
                  << ", mDaug2 = " << mDaug2
                  << ", mDaug3 = " << mDaug3 << std::endl;

        double s13_min = pow(mDaug1 + mDaug3, 2);
        double s13_max = pow(mParent - mDaug2, 2);

        double s23_min = pow(mDaug2 + mDaug3, 2);
        double s23_max = pow(mParent - mDaug1, 2);

        // Get resonance names from model
        const auto &resonance_names = model->names();

        // Get unique resonance names (like chain_names in Julia)
        std::set<std::string> unique_names_set(resonance_names.begin(), resonance_names.end());
        std::vector<std::string> unique_names(unique_names_set.begin(), unique_names_set.end());
        std::sort(unique_names.begin(), unique_names.end());

        std::cout << "Found " << unique_names.size() << " unique resonances (from "
                  << resonance_names.size() << " total chains)" << std::endl;

        // Storage for component intensities - grouped by unique name
        // Using a map similar to weighttuple in EvtGen
        std::map<std::string, std::vector<double>> component_intensities_map;
        std::vector<double> total_intensities;

        // Number of sampling points (like Julia)
        int N1 = 200;
        int N2 = 200;
        int total_points = 0;
        int n_total = N1 * N2; // Julia uses range(..., length=N) which creates N points, not N+1

        std::cout << "Sampling Dalitz plot with " << N1 << " x " << N2 << " grid (Julia method)..." << std::endl;

        // Loop over Dalitz plot - FIXED GRID like Julia
        // Julia: range(min, max, length=N) creates N points including both endpoints
        for (int i = 0; i < N1; i++) // Changed from i <= N1 to i < N1
        {
            double s13 = s13_min + i * (s13_max - s13_min) / (N1 - 1); // Adjusted for N points

            for (int j = 0; j < N2; j++) // Changed from j <= N2 to j < N2
            {
                double s23 = s23_min + j * (s23_max - s23_min) / (N2 - 1); // Adjusted for N points
                double s12 = mParent * mParent + mDaug1 * mDaug1 + mDaug2 * mDaug2 + mDaug3 * mDaug3 - s13 - s23;

                MandelstamTuple mandelstam_calc = {s23, s13, s12};
                //mandelstam_calc = {s12, s13, s23}; // For testing symmetry

                // Check if point is physical using Kibble function (like Julia)
                // Kibble(σs, ms²) = λ(σ1, σ2, σ3) where σ3 = m0² + m1² + m2² + m3² - σ1 - σ2
                double m0_sq = mParent * mParent;
                double m1_sq = mDaug1 * mDaug1;
                double m2_sq = mDaug2 * mDaug2;
                double m3_sq = mDaug3 * mDaug3;

                // Kibble function: λ(λ(M², m1², s23), λ(M², m2², s13), λ(M², m3², s12))
                double l1 = lambda(m0_sq, m1_sq, s23);
                double l2 = lambda(m0_sq, m2_sq, s13);
                double l3 = lambda(m0_sq, m3_sq, s12);
                double kibble = lambda(l1, l2, l3);

                // Also check kinematic bounds (inrange check from xic_pol.cpp)
                bool inrange = (s23 > s23_min) && (s23 < s23_max) &&
                               (s13 > s13_min) && (s13 < s13_max);

                // Skip if not in physical phase space (Kibble < 0 AND inrange means physical)
                if (!(kibble < 0.0 && inrange))
                {
                    continue;
                }

                // Calculate intensities
                double total_intensity = model->intensity(mandelstam_calc, 1);
                // if(total_intensity>0) std::cout << "Point (" << s13 << ", " << s23 << "): Total intensity = " << total_intensity << std::endl;

                // Skip if intensity is invalid
                if (std::isnan(total_intensity) || total_intensity <= 0)
                {
                    continue;
                }

                total_intensities.push_back(total_intensity);

                // Get component intensities
                const auto compintens = model->component_intensities(mandelstam_calc, 1);

                // Group component intensities by name (sum duplicates)
                // Create a temporary map for this point
                std::map<std::string, double> point_intensities;
                for (size_t ind = 0; ind < resonance_names.size() && ind < compintens.size(); ++ind)
                {
                    point_intensities[resonance_names[ind]] += compintens[ind];
                }

                // Store grouped intensities in the main map
                for (const auto &name : unique_names)
                {
                    component_intensities_map[name].push_back(point_intensities[name]);
                }

                total_points++;
            }

            // Progress indicator every 10 rows
            if (i % 10 == 0)
            {
                std::cout << "  Processed row " << i << " / " << N1
                          << " (" << total_points << " valid points so far)" << std::endl;
            }
        }

        std::cout << "Collected " << total_points << " valid Dalitz points." << std::endl;
        std::cout << "Total grid points: " << n_total << std::endl;
        std::cout << "Efficiency: " << (100.0 * total_points / n_total) << "%" << std::endl;

        // Calculate statistics
        ModelResults model_result;
        model_result.model_name = modelname;

        // Total intensity statistics
        double total_mean = std::accumulate(total_intensities.begin(), total_intensities.end(), 0.0) / total_intensities.size();
        double total_variance = 0.0;
        for (const auto &val : total_intensities)
        {
            total_variance += (val - total_mean) * (val - total_mean);
        }
        total_variance /= total_intensities.size();

        model_result.total_intensity_mean = total_mean;
        model_result.total_intensity_stddev = std::sqrt(total_variance / total_intensities.size());

        std::cout << "\nTotal Intensity: " << total_mean << " ± " << model_result.total_intensity_stddev << std::endl;
        std::cout << "\nComponent Intensities (as percentage of total):" << std::endl;
        std::cout << std::string(70, '=') << std::endl;
        std::printf("%-25s | %15s | %15s\n", "Resonance", "Percentage [%]", "Error [%]");
        std::cout << std::string(70, '-') << std::endl;

        // Component statistics - iterate over unique names in map
        for (const auto &name : unique_names)
        {
            const std::vector<double> &intensities = component_intensities_map[name];

            if (intensities.empty())
            {
                std::cout << name << ": No data" << std::endl;
                continue;
            }

            // Calculate mean: sum of all component intensities divided by number of valid points
            double mean = std::accumulate(intensities.begin(), intensities.end(), 0.0) / intensities.size();

            // Calculate variance
            double variance = 0.0;
            for (const auto &val : intensities)
            {
                variance += (val - mean) * (val - mean);
            }
            variance /= intensities.size();

            // Calculate standard error of the mean: SE = sigma / sqrt(N)
            double stddev = std::sqrt(variance / intensities.size());

            // Store results
            ComponentIntensityResult comp_result;
            comp_result.name = name;
            comp_result.mean = mean;
            comp_result.stddev = stddev;
            comp_result.n_points = total_points;

            model_result.components.push_back(comp_result);

            // Output as percentage of total like in EvtGen and Julia
            double percentage = (mean / total_mean) * 100.0;
            double percentage_error = (stddev / total_mean) * 100.0;

            std::printf("%-25s | %15.6f | %15.6f\n", name.c_str(), percentage, percentage_error);
        }

        std::cout << std::string(70, '=') << std::endl;

        all_model_results.push_back(model_result);
    }

    // Save all results to JSON file
    json output;

    for (const auto &model_res : all_model_results)
    {
        json model_json;
        model_json["model_name"] = model_res.model_name;
        model_json["total_intensity_mean"] = model_res.total_intensity_mean;
        model_json["total_intensity_stddev"] = model_res.total_intensity_stddev;

        json components_json = json::array();
        for (const auto &comp : model_res.components)
        {
            json comp_json;
            comp_json["name"] = comp.name;
            comp_json["mean"] = comp.mean;
            comp_json["stddev"] = comp.stddev;
            comp_json["n_points"] = comp.n_points;
            components_json.push_back(comp_json);
        }
        model_json["components"] = components_json;

        output[model_res.model_name] = model_json;
    }

    // Write to file
    std::string output_filename = "json/component_intensities_results_newmodels_test.json";
    std::ofstream output_file(output_filename);
    if (!output_file)
    {
        std::cerr << "Error: Could not open output file: " << output_filename << std::endl;
        return 1;
    }
    output_file << output.dump(2) << std::endl;
    output_file.close();

    std::cout << "\n========================================" << std::endl;
    std::cout << "Results saved to: " << output_filename << std::endl;
    std::cout << "========================================" << std::endl;

    return 0;
}
