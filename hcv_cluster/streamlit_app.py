"""The GUI's Streamlit script, inside the package so that ``hcv-cluster gui`` finds it however hcv-cluster was installed.

Streamlit re-executes this script on every interaction, so the page is built by a function call rather than at import time.
"""
from hcv_cluster import gui

gui.main()
