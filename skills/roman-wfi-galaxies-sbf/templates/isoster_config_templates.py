"""Verified isoster 1.7.0 configuration templates for Roman WFI galaxy modeling.

Copy and adapt x0, y0, eps, pa, and maxsma to your target galaxy.
"""

from __future__ import annotations

from isoster.config import IsosterConfig
from isoster.multiband import IsosterConfigMB


def config_fine_sbf_single_band(
    x0: float, y0: float, eps: float = 0.25, pa: float = 0.85, maxsma: float = 850.0
) -> IsosterConfig:
    """Smoothest single-band L2/L3 model for SBF & shell residuals (-37.8% ripple RMS).

    Pair with:
        isoster.build_isoster_model(
            img.shape, res["isophotes"], fill=np.nan,
            interp_kind="cubic", use_harmonics=True,
            harmonic_orders=[3, 4, 5, 6, 7, 8], harmonic_min_snr=1.5,
        )
    """
    return IsosterConfig(
        x0=x0,
        y0=y0,
        eps=eps,
        pa=pa,
        sma0=10.0,
        minsma=2.0,
        maxsma=maxsma,
        astep=0.05,
        use_eccentric_anomaly=True,
        harmonic_orders=[3, 4, 5, 6, 7, 8],
        integrator="mean",
        sclip=3.0,
        nclip=2,
        lsb_auto_lock=True,
        lsb_auto_lock_integrator="mean",
    )


def config_nir_joint_3band(
    x0: float,
    y0: float,
    eps: float = 0.25,
    pa: float = 0.85,
    maxsma: float = 1750.0,
    bands: list[str] | None = None,
) -> IsosterConfigMB:
    """Simultaneous 3-band dust-free NIR joint fit (F146 + F158 + F213) on stitched L3.

    Uses loose_validity=True so saturated F213 nuclei do not abort the inner fit.
    After fitting NIR jointly with isoster.fit_image_multiband(...), force optical F062
    onto the shared NIR geometry with isoster.fit_image(..., template=res_nir["isophotes"]).
    """
    return IsosterConfigMB(
        bands=bands or ["F146", "F158", "F213"],
        reference_band="F158",
        band_noise_normalization=True,
        multiband_higher_harmonics="independent",
        loose_validity=True,
        x0=x0,
        y0=y0,
        eps=eps,
        pa=pa,
        sma0=15.0,
        minsma=4.0,
        maxsma=maxsma,
        astep=0.08,
        use_eccentric_anomaly=True,
        harmonic_orders=[3, 4],
        integrator="mean",
        sclip=3.0,
        nclip=2,
        lsb_auto_lock=True,
        lsb_auto_lock_integrator="mean",
    )


def config_wide_lsb_mosaic(
    x0: float, y0: float, eps: float = 0.28, pa: float = 0.85, maxsma: float = 830.0
) -> IsosterConfig:
    """Wide-field (>15') binned (0.55"/px) LSB mosaic fit for outer shells and halos."""
    return IsosterConfig(
        x0=x0,
        y0=y0,
        eps=eps,
        pa=pa,
        sma0=10.0,
        minsma=2.0,
        maxsma=maxsma,
        astep=0.08,
        use_eccentric_anomaly=True,
        harmonic_orders=[3, 4],
        integrator="mean",
        sclip=3.0,
        nclip=2,
        lsb_auto_lock=True,
        lsb_auto_lock_integrator="mean",
    )
