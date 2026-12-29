#!/bin/sh
# Linux: start DARSim Studio from a terminal with   ./Start_DARSim_Studio.sh
# (or:  python3 darsim_server.py)
cd "$(dirname "$0")" || exit 1
for p in python3 python; do
  if command -v "$p" >/dev/null 2>&1 && "$p" -c 'import sys; sys.exit(sys.version_info < (3, 9))' 2>/dev/null; then
    echo "Starting DARSim Studio with $(command -v "$p") ..."
    exec "$p" darsim_server.py "$@"
  fi
done
echo "Python 3.9 or newer was not found. Install it with your package manager, e.g.  sudo apt install python3"
exit 1
