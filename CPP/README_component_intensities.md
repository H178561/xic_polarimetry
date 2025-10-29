# Component Intensity Analysis and Model Uncertainties

## Overview

This directory contains C++ programs for analyzing component intensities in three-body decay models and calculating model uncertainties.

## Programs

### 1. xic_component_intensities

Berechnet die Komponenten-Intensitäten für alle definierten Modelle (model0 bis model31).

**Funktionalität:**

- Lädt alle JSON-Modelle aus `json/`
- Sampelt den Dalitz-Plot mit 100x100 Punkten
- Berechnet für jeden Punkt:
  - Gesamt-Intensität
  - Komponenten-Intensitäten für jede Resonanz
- Berechnet statistische Größen (Mittelwert, Standardabweichung)
- Speichert Ergebnisse in `component_intensities_results.json`

**Ausgabe:**

- Komponenten-Intensitäten als Prozentsatz der Gesamt-Intensität
- Statistische Fehler
- Anzahl der ausgewerteten Dalitz-Punkte

**Verwendung:**

```bash
make xic_component_intensities
./xic_component_intensities
```

**Output-Datei:** `json/component_intensities_results.json`

### 2. xic_model_uncertainties

Analysiert die Model Uncertainty durch Vergleich aller Modelle mit dem Referenzmodell (model0).

**Funktionalität:**

- Lädt Ergebnisse aus `json/component_intensities_results.json`
- Verwendet model0 als Referenz
- Berechnet für jede Komponente:
  - Abweichung von model0 für jedes andere Modell
  - Mittlere Abweichung
  - RMS-Abweichung (Model Uncertainty)
  - Min/Max-Bereich der Abweichungen
- Speichert Ergebnisse in `json/model_uncertainties.json`

**Ausgabe:**

- Referenzwerte aus model0
- Abweichungen für jedes Modell
- RMS-Abweichung als Maß für die Model Uncertainty

**Verwendung:**

```bash
make xic_model_uncertainties
./xic_model_uncertainties
```

**Voraussetzung:** `json/component_intensities_results.json` muss existieren

**Output-Datei:** `json/model_uncertainties.json`

### 3. xic_pol_intensities

Erstellt Polarimetrie-Vektorfeld-Plots für ausgewählte Modelle (vereinfachte Version).

**Funktionalität:**

- Berechnet Polarimetrie-Vektoren (α_x, α_y, α_z) auf dem Dalitz-Plot
- Erstellt Vektorfeld-Plots
- Speichert ROOT-Histogramme

**Verwendung:**

```bash
make xic_pol_intensities
./xic_pol_intensities
```

## Workflow

1. **Komponenten-Intensitäten berechnen:**

   ```bash
   make xic_component_intensities
   ./xic_component_intensities
   ```

2. **Model Uncertainties analysieren:**
   ```bash
   make xic_model_uncertainties
   ./xic_model_uncertainties
   ```

## Output-Dateien

### component_intensities_results.json

JSON-Struktur:

```json
{
  "model0": {
    "model_name": "model0",
    "total_intensity_mean": 1.234,
    "total_intensity_stddev": 0.012,
    "components": [
      {
        "name": "Resonance1",
        "mean": 0.456,
        "stddev": 0.005,
        "n_points": 10201
      },
      ...
    ]
  },
  ...
}
```

### model_uncertainties.json

JSON-Struktur:

```json
{
  "components": [
    {
      "name": "Resonance1",
      "reference_percentage": 37.5,
      "mean_deviation": -0.2,
      "rms_deviation": 1.5,
      "min_deviation": -3.1,
      "max_deviation": 2.8,
      "n_models": 31
    },
    ...
  ]
}
```

## Kompilierung

Alle Programme:

```bash
make xic_component_intensities
make xic_model_uncertainties
make xic_pol_intensities
```

Aufräumen:

```bash
make clean
```

## Abhängigkeiten

- EvtGen (R02-02-03)
- ROOT (für Plots in xic_pol_intensities)
- nlohmann/json (JSON-Parsing)
- ThreeBodyDecays Library

## Notizen

- Die Sampling-Auflösung kann in den Programmen angepasst werden (aktuell 100x100)
- Model0 wird automatisch als Referenzmodell verwendet
- Alle Modelle müssen in `json/model*.json` vorhanden sein
