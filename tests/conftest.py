import os
import sys

# Make the `milk` package importable when pytest is run from the repository root.
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
