## MODIFIED Requirements

### Requirement: Start dialog
While nothing is open the start dialog SHALL lead to adding data, to opening a mesh and to the sample harbor, in that order, then list up to four recent
projects and meshes that still exist, and hold nothing else. The whole-globe nest SHALL be offered with the other ways to add a nest, in step 2. The README and the
top of the guide SHALL lead with a mesh on the sphere, and show whole-globe meshes and the control over how smoothly nests join, the
latter with one domain and nest meshed at several growth rates side by side.

#### Scenario: Whole globe round nests already made
- **WHEN** "+ Nest: whole globe" is pressed with two nests in the list
- **THEN** it becomes nest 1 and the two become nests 2 and 3

#### Scenario: A project that was moved
- **WHEN** a recent project is no longer where it was
- **THEN** it is not listed

## ADDED Requirements

### Requirement: Transect
The system SHALL draw, along a line of two or more points, the elevation of the elevation models and of the mesh against distance, with the element sizes (and the
size function, when built) below. The mesh's profile SHALL have a point at every element edge the line crosses. It SHALL give the area below a water level
for both, and their difference in percent, over the part where both have values. Pointing at the plot SHALL mark the place on the map. The
values SHALL be saved as a table, and be available from the command line and Python.

#### Scenario: A flat channel the mesh carries exactly
- **WHEN** a line crosses a mesh whose depths are linear in space
- **THEN** the mesh's profile equals the line's own depths at every crossing

#### Scenario: A channel narrower than the elements
- **WHEN** the elevation model has a channel the elements are too coarse for
- **THEN** the flow area of the mesh is less, and the difference is shown

#### Scenario: A levee
- **WHEN** a line crosses a weir of the mesh
- **THEN** the weir is drawn from the ground to its crest between its two faces, and the table gives its crest there

### Requirement: Dropped files
Files dropped on the viewer SHALL be added as data, or opened when they are a mesh or a project, by their kind. A file SHALL be used where it is when it can be
found by name, size and date; otherwise its contents SHALL be copied to a folder of the user's, and the message SHALL say where. The parts of a shapefile dropped together SHALL
make one layer; a shapefile without its parts SHALL be refused with the names of what is missing. Other kinds of file SHALL be named and left alone.

#### Scenario: Shapefile
- **WHEN** coast.shp, coast.shx, coast.dbf and coast.prj are dropped together
- **THEN** one layer is added

### Requirement: Recent files
The system SHALL remember the last eight projects and meshes opened or saved, over sessions, and offer those that still exist under File.

#### Scenario: Next session
- **WHEN** a project was saved and the viewer is started again
- **THEN** the project is in the list and one click opens it

### Requirement: The map as a picture
The system SHALL save the map as drawn as a PNG picture, one to four times as large as on the screen, drawn at that size and not enlarged, with a title, the colour
bar, the scale bar and the basemap's credits as chosen. The view SHALL be unchanged afterwards.

#### Scenario: Twice the size
- **WHEN** a map of 900 by 800 is saved at twice the size
- **THEN** the picture is 1800 wide and its lines are sharp

### Requirement: Saved views
The system SHALL keep named views (place, zoom, projection) and return to one with a click. They SHALL be kept in the project.

#### Scenario: Reopened project
- **WHEN** a project with a saved view is opened
- **THEN** the view is in the list and returns to the same place
