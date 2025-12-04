#include <nlohmann/json.hpp>
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>
#include <iomanip>
#include <algorithm>

using json = nlohmann::json;

struct PolarimetryValues {
    double avg_alpha_x;
    double avg_alpha_y;
    double avg_alpha_z;
    double avg_alpha_norm;
    double magnitude_from_components;
    double theta;
    double phi;
};

struct UncertaintyResult {
    std::string resonance_name;
    PolarimetryValues default_model;
    
    // Model uncertainties (max deviation from default)
    double model_uncert_ax_plus;
    double model_uncert_ax_minus;
    double model_uncert_ay_plus;
    double model_uncert_ay_minus;
    double model_uncert_az_plus;
    double model_uncert_az_minus;
    double model_uncert_norm_plus;
    double model_uncert_norm_minus;
    
    // Statistical uncertainties (standard deviation)
    double stat_uncert_ax;
    double stat_uncert_ay;
    double stat_uncert_az;
    double stat_uncert_norm;
};

PolarimetryValues extract_values(const json& model_data) {
    PolarimetryValues vals;
    vals.avg_alpha_x = model_data["avg_alpha_x"];
    vals.avg_alpha_y = model_data["avg_alpha_y"];
    vals.avg_alpha_z = model_data["avg_alpha_z"];
    vals.avg_alpha_norm = model_data["avg_alpha_norm"];
    vals.magnitude_from_components = model_data["magnitude_from_components"];
    vals.theta = model_data["theta"];
    vals.phi = model_data["phi"];
    return vals;
}

double calculate_stddev(const std::vector<double>& values, double mean) {
    if (values.empty()) return 0.0;
    
    double sum_sq_diff = 0.0;
    for (double val : values) {
        double diff = val - mean;
        sum_sq_diff += diff * diff;
    }
    return std::sqrt(sum_sq_diff / values.size());
}

UncertaintyResult analyze_resonance(const std::string& resonance_name, const json& resonance_data) {
    UncertaintyResult result;
    result.resonance_name = resonance_name;
    
    // Extract default model values
    result.default_model = extract_values(resonance_data["default_model"]);
    
    // Analyze alternative models for model uncertainty
    double max_ax = result.default_model.avg_alpha_x;
    double min_ax = result.default_model.avg_alpha_x;
    double max_ay = result.default_model.avg_alpha_y;
    double min_ay = result.default_model.avg_alpha_y;
    double max_az = result.default_model.avg_alpha_z;
    double min_az = result.default_model.avg_alpha_z;
    double max_norm = result.default_model.avg_alpha_norm;
    double min_norm = result.default_model.avg_alpha_norm;
    
    if (resonance_data.contains("alternative_models")) {
        for (const auto& alt_model : resonance_data["alternative_models"]) {
            double ax = alt_model["avg_alpha_x"];
            double ay = alt_model["avg_alpha_y"];
            double az = alt_model["avg_alpha_z"];
            double norm = alt_model["avg_alpha_norm"];
            
            max_ax = std::max(max_ax, ax);
            min_ax = std::min(min_ax, ax);
            max_ay = std::max(max_ay, ay);
            min_ay = std::min(min_ay, ay);
            max_az = std::max(max_az, az);
            min_az = std::min(min_az, az);
            max_norm = std::max(max_norm, norm);
            min_norm = std::min(min_norm, norm);
        }
    }
    
    result.model_uncert_ax_plus = max_ax - result.default_model.avg_alpha_x;
    result.model_uncert_ax_minus = result.default_model.avg_alpha_x - min_ax;
    result.model_uncert_ay_plus = max_ay - result.default_model.avg_alpha_y;
    result.model_uncert_ay_minus = result.default_model.avg_alpha_y - min_ay;
    result.model_uncert_az_plus = max_az - result.default_model.avg_alpha_z;
    result.model_uncert_az_minus = result.default_model.avg_alpha_z - min_az;
    result.model_uncert_norm_plus = max_norm - result.default_model.avg_alpha_norm;
    result.model_uncert_norm_minus = result.default_model.avg_alpha_norm - min_norm;
    
    // Analyze statistical samples for statistical uncertainty
    std::vector<double> stat_ax, stat_ay, stat_az, stat_norm;
    
    if (resonance_data.contains("statistical_samples")) {
        for (const auto& stat_sample : resonance_data["statistical_samples"]) {
            stat_ax.push_back(stat_sample["avg_alpha_x"]);
            stat_ay.push_back(stat_sample["avg_alpha_y"]);
            stat_az.push_back(stat_sample["avg_alpha_z"]);
            stat_norm.push_back(stat_sample["avg_alpha_norm"]);
        }
    }
    
    result.stat_uncert_ax = calculate_stddev(stat_ax, result.default_model.avg_alpha_x);
    result.stat_uncert_ay = calculate_stddev(stat_ay, result.default_model.avg_alpha_y);
    result.stat_uncert_az = calculate_stddev(stat_az, result.default_model.avg_alpha_z);
    result.stat_uncert_norm = calculate_stddev(stat_norm, result.default_model.avg_alpha_norm);
    
    return result;
}

void print_results(const UncertaintyResult& result) {
    std::cout << "\n========================================" << std::endl;
    std::cout << "Resonance: " << result.resonance_name << std::endl;
    std::cout << "========================================" << std::endl;
    
    std::cout << std::fixed << std::setprecision(6);
    
    std::cout << "\nDefault Model Values:" << std::endl;
    std::cout << "  α_x = " << result.default_model.avg_alpha_x << std::endl;
    std::cout << "  α_y = " << result.default_model.avg_alpha_y << std::endl;
    std::cout << "  α_z = " << result.default_model.avg_alpha_z << std::endl;
    std::cout << "  |α| = " << result.default_model.avg_alpha_norm << std::endl;
    std::cout << "  θ   = " << result.default_model.theta << " rad = " 
              << (result.default_model.theta * 180.0 / M_PI) << "°" << std::endl;
    std::cout << "  φ   = " << result.default_model.phi << " rad = " 
              << (result.default_model.phi * 180.0 / M_PI) << "°" << std::endl;
    
    std::cout << "\nModel Uncertainties (max deviation):" << std::endl;
    std::cout << "  α_x: +" << result.model_uncert_ax_plus 
              << " / -" << result.model_uncert_ax_minus << std::endl;
    std::cout << "  α_y: +" << result.model_uncert_ay_plus 
              << " / -" << result.model_uncert_ay_minus << std::endl;
    std::cout << "  α_z: +" << result.model_uncert_az_plus 
              << " / -" << result.model_uncert_az_minus << std::endl;
    std::cout << "  |α|: +" << result.model_uncert_norm_plus 
              << " / -" << result.model_uncert_norm_minus << std::endl;
    
    std::cout << "\nStatistical Uncertainties (std dev):" << std::endl;
    std::cout << "  σ(α_x) = " << result.stat_uncert_ax << std::endl;
    std::cout << "  σ(α_y) = " << result.stat_uncert_ay << std::endl;
    std::cout << "  σ(α_z) = " << result.stat_uncert_az << std::endl;
    std::cout << "  σ(|α|) = " << result.stat_uncert_norm << std::endl;
    
    std::cout << "\nFormatted with uncertainties:" << std::endl;
    std::cout << "  α_x = " << result.default_model.avg_alpha_x 
              << " ± " << result.stat_uncert_ax << " (stat) "
              << " +" << result.model_uncert_ax_plus 
              << " -" << result.model_uncert_ax_minus << " (syst)" << std::endl;
    std::cout << "  α_y = " << result.default_model.avg_alpha_y 
              << " ± " << result.stat_uncert_ay << " (stat) "
              << " +" << result.model_uncert_ay_plus 
              << " -" << result.model_uncert_ay_minus << " (syst)" << std::endl;
    std::cout << "  α_z = " << result.default_model.avg_alpha_z 
              << " ± " << result.stat_uncert_az << " (stat) "
              << " +" << result.model_uncert_az_plus 
              << " -" << result.model_uncert_az_minus << " (syst)" << std::endl;
    std::cout << "  |α| = " << result.default_model.avg_alpha_norm 
              << " ± " << result.stat_uncert_norm << " (stat) "
              << " +" << result.model_uncert_norm_plus 
              << " -" << result.model_uncert_norm_minus << " (syst)" << std::endl;
}

int main(int argc, char* argv[]) {
    std::string jsonFilePath = "json/resonance_polarimetry_data.json";
    
    // Allow specifying a specific resonance as command-line argument
    std::string specificResonance = "";
    if (argc > 1) {
        specificResonance = argv[1];
    }
    
    // Load JSON file
    std::ifstream file(jsonFilePath);
    if (!file) {
        std::cerr << "Error: Could not open file " << jsonFilePath << std::endl;
        return 1;
    }
    
    json data;
    try {
        file >> data;
    } catch (const std::exception& e) {
        std::cerr << "Error parsing JSON: " << e.what() << std::endl;
        return 1;
    }
    
    std::cout << "Loaded polarimetry data from: " << jsonFilePath << std::endl;
    std::cout << "Found " << data.size() << " resonances" << std::endl;
    
    // Process resonances
    std::vector<UncertaintyResult> results;
    
    for (auto& [resonance_name, resonance_data] : data.items()) {
        // Filter by specific resonance if requested
        if (!specificResonance.empty() && resonance_name != specificResonance) {
            continue;
        }
        
        UncertaintyResult result = analyze_resonance(resonance_name, resonance_data);
        results.push_back(result);
        print_results(result);
    }
    
    if (results.empty() && !specificResonance.empty()) {
        std::cerr << "\nError: Resonance '" << specificResonance << "' not found!" << std::endl;
        std::cerr << "Available resonances:" << std::endl;
        for (auto& [name, _] : data.items()) {
            std::cerr << "  - " << name << std::endl;
        }
        return 1;
    }
    
    std::cout << "\n========================================" << std::endl;
    std::cout << "Summary: Processed " << results.size() << " resonance(s)" << std::endl;
    std::cout << "========================================\n" << std::endl;
    
    // Generate LaTeX tables
    std::cout << "\n\n" << std::endl;
    std::cout << "========================================" << std::endl;
    std::cout << "LaTeX Tables" << std::endl;
    std::cout << "========================================\n" << std::endl;
    

    // Table 1: All resonances with alpha_z values
    std::cout << "\n% Table: All resonances with alpha_z values" << std::endl;
    std::cout << "\\begin{table}[htbp]" << std::endl;
    std::cout << "\\centering" << std::endl;
    std::cout << "\\caption{Phase-space averaged $\\alpha_z$ values for all resonances}" << std::endl;
    std::cout << "\\begin{tabular}{lc}" << std::endl;
    std::cout << "\\hline\\hline" << std::endl;
    std::cout << "Resonance & $\\alpha_z$ [$10^{-3}$] \\\\" << std::endl;
    std::cout << "\\hline \\noalign{\\vskip 0.1cm}" << std::endl;
    
    for (const auto& result : results) {
        std::cout << result.resonance_name << " & $";
        std::cout << std::fixed << std::setprecision(1) << (result.default_model.avg_alpha_z * 1e3);
        std::cout << " \\pm " << std::setprecision(1) << (result.stat_uncert_az * 1e3) << "";
        
        // Format systematic uncertainties
        if (result.model_uncert_az_plus > 1e-6 || result.model_uncert_az_minus > 1e-6) {
            std::cout << "\\,^{+" << std::setprecision(1) << (result.model_uncert_az_plus * 1e3) << "}";
            std::cout << "_{-" << std::setprecision(1) << (result.model_uncert_az_minus * 1e3) << "}";
        }
        std::cout << "$ \\\\ \\noalign{\\vskip 0.1cm}" << std::endl;
    }
    
    std::cout << "\\hline\\hline" << std::endl;
    std::cout << "\\end{tabular}" << std::endl;
    std::cout << "\\label{tab:all_resonances_alphaz}" << std::endl;
    std::cout << "\\end{table}" << std::endl;
    
    // Table 2: K(892) and K2(1430) detailed tables
    for (const auto& result : results) {
        if (result.resonance_name == "K(892)") {
            std::cout << "\n\n% Table: K*(892) detailed polarimetry values" << std::endl;
            std::cout << "\\begin{table}[htbp]" << std::endl;
            std::cout << "\\centering" << std::endl;
            std::cout << "\\caption{Phase-space averaged polarimetry values for $K^*(892)$}" << std::endl;
            std::cout << "\\begin{tabular}{lc}" << std::endl;
            std::cout << "\\hline\\hline" << std::endl;
            std::cout << "Component & Value [$10^{-3}$] \\\\" << std::endl;
            std::cout << "\\hline" << std::endl;
            
            // alpha_x
            std::cout << "$\\alpha_x$ & $";
            std::cout << std::fixed << std::setprecision(1) << (result.default_model.avg_alpha_x * 1e3);
            std::cout << " \\pm " << std::setprecision(1) << (result.stat_uncert_ax * 1e3) << "\\text{ (stat)}";
            if (result.model_uncert_ax_plus > 1e-6 || result.model_uncert_ax_minus > 1e-6) {
                std::cout << "\\,^{+" << std::setprecision(1) << (result.model_uncert_ax_plus * 1e3) << "}";
                std::cout << "_{-" << std::setprecision(1) << (result.model_uncert_ax_minus * 1e3) << "}\\text{ (syst)}";
            }
            std::cout << "$ \\\\" << std::endl;
            
            // alpha_z
            std::cout << "$\\alpha_z$ & $";
            std::cout << std::fixed << std::setprecision(1) << (result.default_model.avg_alpha_z * 1e3);
            std::cout << " \\pm " << std::setprecision(1) << (result.stat_uncert_az * 1e3) << "\\text{ (stat)}";
            if (result.model_uncert_az_plus > 1e-6 || result.model_uncert_az_minus > 1e-6) {
                std::cout << "\\,^{+" << std::setprecision(1) << (result.model_uncert_az_plus * 1e3) << "}";
                std::cout << "_{-" << std::setprecision(1) << (result.model_uncert_az_minus * 1e3) << "}\\text{ (syst)}";
            }
            std::cout << "$ \\\\" << std::endl;
            
            // |alpha|
            std::cout << "$|\\alpha|$ & $";
            std::cout << std::fixed << std::setprecision(1) << (result.default_model.avg_alpha_norm * 1e3);
            std::cout << " \\pm " << std::setprecision(1) << (result.stat_uncert_norm * 1e3) << "\\text{ (stat)}";
            if (result.model_uncert_norm_plus > 1e-6 || result.model_uncert_norm_minus > 1e-6) {
                std::cout << "\\,^{+" << std::setprecision(1) << (result.model_uncert_norm_plus * 1e3) << "}";
                std::cout << "_{-" << std::setprecision(1) << (result.model_uncert_norm_minus * 1e3) << "}\\text{ (syst)}";
            }
            std::cout << "$ \\\\" << std::endl;
            
            std::cout << "\\hline\\hline" << std::endl;
            std::cout << "\\end{tabular}" << std::endl;
            std::cout << "\\label{tab:k892_polarimetry}" << std::endl;
            std::cout << "\\end{table}" << std::endl;
        }
        
        if (result.resonance_name == "K2(1430)") {
            std::cout << "\n\n% Table: K2*(1430) detailed polarimetry values" << std::endl;
            std::cout << "\\begin{table}[htbp]" << std::endl;
            std::cout << "\\centering" << std::endl;
            std::cout << "\\caption{Phase-space averaged polarimetry values for $K_2^*(1430)$}" << std::endl;
            std::cout << "\\begin{tabular}{lc}" << std::endl;
            std::cout << "\\hline\\hline" << std::endl;
            std::cout << "Component & Value [$10^{-3}$] \\\\" << std::endl;
            std::cout << "\\hline" << std::endl;
            
            // alpha_x
            std::cout << "$\\alpha_x$ & $";
            std::cout << std::fixed << std::setprecision(1) << (result.default_model.avg_alpha_x * 1e3);
            std::cout << " \\pm " << std::setprecision(1) << (result.stat_uncert_ax * 1e3) << "\\text{ (stat)}";
            if (result.model_uncert_ax_plus > 1e-6 || result.model_uncert_ax_minus > 1e-6) {
                std::cout << "\\,^{+" << std::setprecision(1) << (result.model_uncert_ax_plus * 1e3) << "}";
                std::cout << "_{-" << std::setprecision(1) << (result.model_uncert_ax_minus * 1e3) << "}\\text{ (syst)}";
            }
            std::cout << "$ \\\\" << std::endl;
            
            // alpha_z
            std::cout << "$\\alpha_z$ & $";
            std::cout << std::fixed << std::setprecision(1) << (result.default_model.avg_alpha_z * 1e3);
            std::cout << " \\pm " << std::setprecision(1) << (result.stat_uncert_az * 1e3) << "\\text{ (stat)}";
            if (result.model_uncert_az_plus > 1e-6 || result.model_uncert_az_minus > 1e-6) {
                std::cout << "\\,^{+" << std::setprecision(1) << (result.model_uncert_az_plus * 1e3) << "}";
                std::cout << "_{-" << std::setprecision(1) << (result.model_uncert_az_minus * 1e3) << "}\\text{ (syst)}";
            }
            std::cout << "$ \\\\" << std::endl;
            
            // |alpha|
            std::cout << "$|\\alpha|$ & $";
            std::cout << std::fixed << std::setprecision(1) << (result.default_model.avg_alpha_norm * 1e3);
            std::cout << " \\pm " << std::setprecision(1) << (result.stat_uncert_norm * 1e3) << "\\text{ (stat)}";
            if (result.model_uncert_norm_plus > 1e-6 || result.model_uncert_norm_minus > 1e-6) {
                std::cout << "\\,^{+" << std::setprecision(1) << (result.model_uncert_norm_plus * 1e3) << "}";
                std::cout << "_{-" << std::setprecision(1) << (result.model_uncert_norm_minus * 1e3) << "}\\text{ (syst)}";
            }
            std::cout << "$ \\\\" << std::endl;
            
            std::cout << "\\hline\\hline" << std::endl;
            std::cout << "\\end{tabular}" << std::endl;
            std::cout << "\\label{tab:k21430_polarimetry}" << std::endl;
            std::cout << "\\end{table}" << std::endl;
        }
    }
    
    std::cout << "\n" << std::endl;
    
    return 0;
}
