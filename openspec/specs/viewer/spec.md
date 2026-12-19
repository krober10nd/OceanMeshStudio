# Viewer Specification

## Purpose
The browser interface (gui/index.html, gui/server.py).

## Requirements

### Requirement: Two stages
The system SHALL organise work as 1 Build mesh (inputs, nests and domain, size, generate) and 2 Improve mesh (walkthrough, select, edit by hand, automatic improvement, bathymetry, nodal attributes, run control, boundaries, mesh operations, checks, statistics, messages).

#### Scenario: Stage switch
- **WHEN** Improve mesh is chosen
- **THEN** the right pane shows the improvement panels

### Requirement: Map
The system SHALL draw the mesh with WebGL2 over optional basemaps (OpenTopoMap, NOAA charts...), latitude/longitude lines with a chosen spacing, a quality panel with before/after histograms, and fill by quality, size, topobathymetry or any field.

#### Scenario: Graticule
- **WHEN** a spacing is chosen
- **THEN** lines are drawn at that spacing

### Requirement: Layers
The system SHALL list layers in groups (mesh, inputs, built, other, imagery) with per-layer settings, and with 'follow' move the right pane to the matching section (can be turned off).

#### Scenario: Follow
- **WHEN** a nest's layer is clicked
- **THEN** the nest's card is shown

### Requirement: Keyboard and Stop
The system SHALL offer a shortcuts panel (scrollable, own-platform keys) and a Stop button (Esc) for long jobs.

#### Scenario: Shortcuts
- **WHEN** ? is pressed
- **THEN** the panel opens and can scroll

### Requirement: Branding
The system SHALL show the OceanMeshStudio icon and name with 'Keith Roberts' in the title bar and tab icon; logos for light, dark and either background live in docs/logo.

#### Scenario: Tab icon
- **WHEN** the page opens
- **THEN** the browser tab shows the globe icon
