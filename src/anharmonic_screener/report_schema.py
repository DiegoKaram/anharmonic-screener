"""Report labels, units, and section groupings."""

REPORT_SECTIONS = [
    {
        "title": "Harmonic vs fit k",
        "main": [
            "fit_frequency_shift_percent",
            "fit_k_shift_percent",
        ],
        "additional": [
            "harmonic_wavenumber_cm",
            "computed_harmonic_wavenumber_cm",
            "harmonic_metadata_relative_difference",
            "fit_wavenumber_cm",
            "k_harm_hartree_per_bohr2",
            "k2_fit_hartree_per_bohr2",
            "q_zp_bohr",
            "scan_half_width_over_qzp",
        ],
    },
    {
        "title": "Anharmonic terms",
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
        "title": "DVR sanity check",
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
    "harmonic_wavenumber_cm": "harmonic frequency",
    "computed_harmonic_wavenumber_cm": "computed harmonic frequency",
    "harmonic_metadata_relative_difference": "harmonic metadata difference",
    "fit_wavenumber_cm": "fit frequency",
    "fit_frequency_shift_fraction": "fit frequency shift",
    "fit_frequency_shift_percent": "fit frequency shift",
    "fit_k_shift_fraction": "fit k shift",
    "fit_k_shift_percent": "fit k shift",
    "k_harm_hartree_per_bohr2": "harmonic k",
    "k2_fit_hartree_per_bohr2": "fit k2",
    "k3_fit_hartree_per_bohr3": "fit k3",
    "k4_fit_hartree_per_bohr4": "fit k4",
    "q_zp_bohr": "zero-point amplitude",
    "scan_half_width_over_qzp": "scan half-width / q_zp",
    "cubic_ratio_zp": "cubic ratio at q_zp",
    "quartic_ratio_zp": "quartic ratio at q_zp",
    "rms_anharm_hartree": "RMS anharmonicity",
    "rms_anharm_cm": "RMS anharmonicity",
    "rms_anharm_over_zpe": "RMS anharmonicity / ZPE",
    "rms_anharm_over_scan_span": "RMS anharmonicity / scan span",
    "softening_plus_zp": "curvature drift at +q_zp",
    "softening_minus_zp": "curvature drift at -q_zp",
    "softening_avg_zp": "average curvature drift",
    "asymmetry_mean": "mean asymmetry",
    "asymmetry_max": "max asymmetry",
    "dvr_fundamental_cm": "DVR fundamental",
    "dvr_shift_cm": "DVR shift from harmonic",
    "dvr_spacing_drop_cm": "DVR spacing drop",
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
