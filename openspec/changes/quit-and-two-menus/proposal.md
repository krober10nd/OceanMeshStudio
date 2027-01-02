# Change: Quit, and two menus

## Why
Keith, 1 January 2027: there should be a *Quit* that suggests saving unsaved work and ends cleanly, and the File menu should be better organized or split into two. Until now only Ctrl+C in the window of the terminal ended the program, and *File* held 15 entries of all kinds.

## What Changes
- *File, Quit* ends the program. With unsaved work it offers to save first; while something runs it asks whether to stop it. Its copy of unsaved work goes when it is saved or given up.
- *File* has Project, Mesh, Export and Quit; *Settings and help* has the settings, the examples and the help. *Start over* is called *New project*. *Save mesh* and *Save mesh as* are in the menu too.
- In windows narrower than about 1,500 pixels, buttons that the menus hold as well give way, so that the menus and *Add data* stay within reach.
- Fixed: unticking *include the mesh* when saving a project had no effect.

## Impact
- `gui/autosave.py` (`unsaved`, `quit`), `gui/server.py` (`/api/quit`, `/ended`), the page. No file format changes.
