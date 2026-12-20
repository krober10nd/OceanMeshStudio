## ADDED Requirements

### Requirement: File text shown as text
Text that comes from files SHALL be inserted into the page as text, never as markup:
- layer names and paths;
- coordinate-system labels and notes;
- file names in the file browser.
A crafted file name or .prj therefore cannot run script in the viewer.

#### Scenario: Markup in a file name and a projection name
- **WHEN** a layer named `coast<img src=y onerror=...>` and a layer whose coordinate system is named with an `<img>`
  tag are added and their details opened
- **THEN** no image element is created, no script runs, and both names are shown literally
