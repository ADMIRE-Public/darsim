#!/bin/bash
# macOS: double-click this file to start DARSim Studio.
# (First time only: if macOS refuses to open it, right-click it and choose "Open".)
cd "$(dirname "$0")" || exit 1
for p in python3 /opt/homebrew/bin/python3 /usr/local/bin/python3 /opt/anaconda3/bin/python3 /usr/bin/python3; do
  if command -v "$p" >/dev/null 2>&1 && "$p" -c 'import sys; sys.exit(sys.version_info < (3, 9))' 2>/dev/null; then
    echo "Starting DARSim Studio with $p ..."
    "$p" darsim_server.py "$@"
    status=$?
    [ $status -ne 0 ] && read -r -p "DARSim Studio stopped with an error (see above). Press Enter to close."
    exit $status
  fi
done
echo "Python 3.9 or newer was not found."
echo "Install it from https://www.python.org/downloads/ (or run: xcode-select --install), then start again."
read -r -p "Press Enter to close."
exit 1
