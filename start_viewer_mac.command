#!/bin/bash
# Double-click to start (open or build a mesh in the page), or run:  ./start_viewer_mac.command mesh.14 --dt 2
cd "$(dirname "$0")"
python3 -m oceanmeshstudio gui "$@"
