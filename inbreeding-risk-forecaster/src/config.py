"""Configuration for Inbreeding Risk Forecaster."""

CRITICAL_F_THRESHOLD = 0.25
HIGH_F_THRESHOLD = 0.125

MIN_ROH_LENGTH_KB = 1500   # shorter runs are mostly shared ancient background
MAX_GAP_KB = 1000          # a run never crosses a longer stretch without sites

CRITICAL_NE_THRESHOLD = 50
HIGH_RISK_NE_THRESHOLD = 100
MODERATE_F_THRESHOLD = 0.0625
MODERATE_NE_THRESHOLD = 200
