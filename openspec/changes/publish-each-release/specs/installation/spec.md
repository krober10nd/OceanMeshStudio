## ADDED Requirements

### Requirement: Files for each release
Publishing a release on GitHub SHALL attach a wheel and a source package built from that release's tag, after the wheel has been installed and has built the sample harbor on Windows, macOS and Linux.

#### Scenario: A release is published
- **WHEN** the release `v1.9.0` is published and the software's version is 1.9.0
- **THEN** both files are attached, and the installed software names version 1.9.0 and the commit of the tag

#### Scenario: Tag and version differ
- **WHEN** the release `v1.9.0` is published and the software's version is 1.8.0
- **THEN** the job stops, names both, and attaches and publishes nothing

### Requirement: Python Package Index
The files attached to a release SHALL be published on the Python Package Index after Keith Roberts approves it, without a password or key kept in the repository.

#### Scenario: Not approved
- **WHEN** the files are attached and the step is not approved
- **THEN** nothing is published on the index and the release on GitHub is unchanged

#### Scenario: The page on the index
- **WHEN** the project's page on the index is opened
- **THEN** its pictures show and its links open, both as they were at that release's tag

### Requirement: Windows app
The system SHALL be offered in the Microsoft Store as an app that holds its own Python, numpy and scipy, and needs nothing else installed.

#### Scenario: A computer without Python
- **WHEN** the app is installed from the Store on Windows and started from the Start menu
- **THEN** the viewer opens in the browser without a security warning or a console window, and the sample harbor can be built

#### Scenario: Another Python on the computer
- **WHEN** the computer has its own Python with other versions of numpy or scipy
- **THEN** the app uses only its own, and leaves the other unchanged

#### Scenario: Started twice
- **WHEN** the app is started while its viewer is running
- **THEN** the running viewer is shown, and no second one is started
