- [x] Keith agrees to the proposal and its decisions
## A. Files for each release
- [x] One place for the version; test that it is the one in the installed package
- [x] `docs/tools/release_files.py`: source from `git archive`, links written out in full, tag against version; tests
- [x] `release.yml`: build, try on Windows, macOS and Linux, attach; by hand for an older release
- [x] Try the whole job without publishing (the pull request does; GitHub starts a job by hand only once it is on `main`)
- [ ] After the merge: started by hand for 1.8.0, the first time files are attached
## B. The Python Package Index
- [x] The publishing step, waiting for approval in the environment `pypi`; nothing is sent until the variable `PYPI` is on
- [ ] Keith: account, pending publisher, environment
- [ ] First version published; `pip install oceanmeshstudio` tried on a clean computer
## C. The Windows app
- [x] Quit in the File menu, stopping by itself (app only), a second start; server tests and a browser check; guide
- [x] Package with its own Python, numpy and scipy; icons; *Open with*
- [x] In the job on Windows: installed with a test signature, started, sample harbor built, several cores used, stopped, removed; the Store's certification kit
- [ ] Keith: developer account, name, first version sent in
- [ ] Tried from the Store on a computer without Python
## D. Instructions
- [x] README, guide, `packaging/README.md`, `docs/PRIVACY.md`
- [ ] The Store and the index first in README and guide, once both are there (the text is in `packaging/README.md`)
