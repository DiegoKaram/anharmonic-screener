"""Report labels, units, and section groupings."""

REPORT_SECTIONS = [
    {
        "title": "Harmonic reference vs fitted curvature",
        "main": [
            "fit_frequency_shift_percent",
            "fit_k_shift_percent",
        ],
        "additional": [
            "harmonic_wavenumber_cm",
            "fit_wavenumber_cm",
            "k_harm_hartree_per_bohr2",
            "k2_fit_hartree_per_bohr2",
        ],
    },
    {
        "title": "Polynomial shape diagnostics",
        "main": [
            "cubic_ratio_zp",
            "quartic_ratio_zp",
            "rms_anharm_cm",
            "softening_plus_zp",
            "softening_minus_zp",
            "softening_avg_zp",
            "asymmetry_max",
        ],
        "additional": [
            "k3_fit_hartree_per_bohr3",
            "k4_fit_hartree_per_bohr4",
            "rms_anharm_hartree",
            "rms_anharm_over_zpe",
            "rms_anharm_over_scan_span",
            "asymmetry_mean",
        ],
    },
    {
        "title": "Fit and scan health checks",
        "main": [
            "gradient_ratio_zp",
            "harmonic_metadata_relative_difference",
            "scan_half_width_over_qzp",
        ],
        "additional": [
            "computed_harmonic_wavenumber_cm",
            "gradient_fit_hartree_per_bohr",
            "q_zp_bohr",
        ],
    },
    {
        "title": "1D DVR sanity checks",
        "main": [
            "dvr_shift_cm",
            "dvr_edge_probability_e0",
            "dvr_edge_probability_e1",
        ],
        "additional": [
            "dvr_fundamental_cm",
            "dvr_spacing_drop_cm",
        ],
    },
]


METRIC_LABELS = {
    "harmonic_wavenumber_cm": "harmonic reference wavenumber",
    "computed_harmonic_wavenumber_cm": "computed harmonic reference wavenumber",
    "harmonic_metadata_relative_difference": "harmonic metadata difference",
    "fit_wavenumber_cm": "wavenumber implied by fitted curvature",
    "fit_frequency_shift_fraction": "fit frequency shift",
    "fit_frequency_shift_percent": "fitted-curvature wavenumber delta",
    "fit_k_shift_fraction": "fitted curvature delta",
    "fit_k_shift_percent": "fitted curvature delta",
    "k_harm_hartree_per_bohr2": "harmonic reference curvature",
    "gradient_fit_hartree_per_bohr": "fit gradient at q=0",
    "gradient_ratio_zp": "stationarity ratio at q_zp",
    "k2_fit_hartree_per_bohr2": "fit k2",
    "k3_fit_hartree_per_bohr3": "fit k3",
    "k4_fit_hartree_per_bohr4": "fit k4",
    "q_zp_bohr": "zero-point amplitude",
    "scan_half_width_over_qzp": "scan half-width / q_zp",
    "cubic_ratio_zp": "cubic ratio at q_zp",
    "quartic_ratio_zp": "quartic ratio at q_zp",
    "rms_anharm_hartree": "sample RMS PES-harmonic residual",
    "rms_anharm_cm": "sample RMS PES-harmonic residual",
    "rms_anharm_over_zpe": "sample RMS residual / ZPE",
    "rms_anharm_over_scan_span": "sample RMS residual / scan span",
    "softening_plus_zp": "curvature drift at +q_zp",
    "softening_minus_zp": "curvature drift at -q_zp",
    "softening_avg_zp": "average curvature drift",
    "asymmetry_mean": "mean asymmetry",
    "asymmetry_max": "max asymmetry",
    "dvr_fundamental_cm": "1D DVR first spacing",
    "dvr_shift_cm": "1D DVR first-spacing delta vs harmonic",
    "dvr_spacing_drop_cm": "1D DVR spacing drop",
    "dvr_edge_probability_e0": "DVR edge probability E0",
    "dvr_edge_probability_e1": "DVR edge probability E1",
}


METRIC_UNITS = {
    "harmonic_wavenumber_cm": "cm^-1",
    "computed_harmonic_wavenumber_cm": "cm^-1",
    "fit_wavenumber_cm": "cm^-1",
    "fit_frequency_shift_percent": "%",
    "fit_k_shift_percent": "%",
    "k_harm_hartree_per_bohr2": "Eh/bohr^2",
    "gradient_fit_hartree_per_bohr": "Eh/bohr",
    "k2_fit_hartree_per_bohr2": "Eh/bohr^2",
    "k3_fit_hartree_per_bohr3": "Eh/bohr^3",
    "k4_fit_hartree_per_bohr4": "Eh/bohr^4",
    "q_zp_bohr": "bohr",
    "rms_anharm_hartree": "Eh",
    "rms_anharm_cm": "cm^-1",
    "dvr_fundamental_cm": "cm^-1",
    "dvr_shift_cm": "cm^-1",
    "dvr_spacing_drop_cm": "cm^-1",
}


def main_metric_keys() -> list[str]:
    keys = []
    for section in REPORT_SECTIONS:
        for key in section["main"]:
            if key not in keys:
                keys.append(key)
    return keys
