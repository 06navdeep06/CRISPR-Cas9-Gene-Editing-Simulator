"""
CRISPR-Cas9 Simulation Utilities

This package contains utility functions for the CRISPR-Cas9 simulation. The sequence
helpers are pure Python; the plotting helpers need matplotlib and dna-features-viewer
and stay None if those are not installed, so the core logic imports either way.
"""

is_valid_pam = None
reverse_complement = None
find_pam_sites = None
plot_editing_results = None
plot_delivery_efficiency = None
plot_sequence_alignment = None

try:
    from CRISPRcas9_simV3.utils.sequence_utils import is_valid_pam, reverse_complement, find_pam_sites
except ImportError:
    from .sequence_utils import is_valid_pam, reverse_complement, find_pam_sites

try:  # plotting is optional
    try:
        from CRISPRcas9_simV3.utils.visualization import (
            plot_editing_results, plot_delivery_efficiency, plot_sequence_alignment,
        )
    except ImportError:
        from .visualization import plot_editing_results, plot_delivery_efficiency, plot_sequence_alignment
except ImportError:
    pass

__all__ = [
    'is_valid_pam', 'reverse_complement', 'find_pam_sites',
    'plot_editing_results', 'plot_delivery_efficiency', 'plot_sequence_alignment',
]
