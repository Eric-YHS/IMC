"""SSIM computation matching the IMC 2026 official evaluator spec."""

from __future__ import annotations

from typing import Literal
import numpy as np
from scipy.ndimage import correlate


# Official constants
K1 = 0.01
K2 = 0.03
L = 255.0
C1 = (K1 * L) ** 2   # 6.5025
C2 = (K2 * L) ** 2   # 58.5225
WINDOW_SIZE = 11


def _gaussian_window(size: int = WINDOW_SIZE, sigma: float = 1.5) -> np.ndarray:
    """Create a normalized 2D Gaussian window for discrete convolution."""
    ax = np.arange(-(size // 2), size // 2 + 1, dtype=np.float64)
    xx, yy = np.meshgrid(ax, ax, indexing="xy")
    kernel = np.exp(-(xx * xx + yy * yy) / (2.0 * sigma * sigma))
    return kernel / kernel.sum()


def _uniform_window(size: int = WINDOW_SIZE) -> np.ndarray:
    """Create a normalized uniform 11x11 window."""
    return np.full((size, size), 1.0 / (size * size), dtype=np.float64)


def _ssim_map(img1: np.ndarray, img2: np.ndarray, window: np.ndarray) -> np.ndarray:
    """Compute SSIM map for a single-channel image pair.

    Parameters
    ----------
    img1, img2 : (H, W) float64
    window : (K, K) float64, normalized convolution kernel

    Returns
    -------
    ssim_map : (H, W) float64
    """
    pad = WINDOW_SIZE // 2
    # Use 'reflect' padding to match common SSIM implementations.
    # The official spec does not define padding; 'reflect' is scikit-image default.
    mu1 = correlate(img1, window, mode="reflect", cval=0.0)
    mu2 = correlate(img2, window, mode="reflect", cval=0.0)

    mu1_sq = mu1 * mu1
    mu2_sq = mu2 * mu2
    mu1_mu2 = mu1 * mu2

    sigma1_sq = correlate(img1 * img1, window, mode="reflect", cval=0.0) - mu1_sq
    sigma2_sq = correlate(img2 * img2, window, mode="reflect", cval=0.0) - mu2_sq
    sigma12 = correlate(img1 * img2, window, mode="reflect", cval=0.0) - mu1_mu2

    numerator = (2.0 * mu1_mu2 + C1) * (2.0 * sigma12 + C2)
    denominator = (mu1_sq + mu2_sq + C1) * (sigma1_sq + sigma2_sq + C2)

    ssim_map = numerator / (denominator + 1e-12)
    return ssim_map


def _foreground_mask(img1: np.ndarray, img2: np.ndarray,
                     bg_val: float | np.ndarray) -> np.ndarray:
    """Return mask of windows to include (True = include).

    A window is excluded only when its center pixel is background in BOTH images.
    """
    if img1.ndim == 3:
        # RGB normal map: background is (127.5, 127.5, 127.5) in all channels
        bg = np.asarray(bg_val, dtype=np.float64)
        is_bg1 = np.all(np.abs(img1 - bg) < 1e-6, axis=2)
        is_bg2 = np.all(np.abs(img2 - bg) < 1e-6, axis=2)
    else:
        is_bg1 = np.abs(img1 - bg_val) < 1e-6
        is_bg2 = np.abs(img2 - bg_val) < 1e-6

    both_bg = is_bg1 & is_bg2
    return ~both_bg


def ssim_channel(img1: np.ndarray, img2: np.ndarray,
                 window: np.ndarray,
                 bg_val1: float, bg_val2: float) -> float:
    """SSIM for a single-channel image pair with foreground masking."""
    ssim = _ssim_map(img1, img2, window)
    mask = _foreground_mask(img1, img2, bg_val1)
    # For single channel, bg_val1 == bg_val2; mask uses img1 vs img2 background.
    # We already pass bg_val1 for both, which is correct.
    if not np.any(mask):
        return 1.0
    return float(np.mean(ssim[mask]))


def ssim_rgb(img1: np.ndarray, img2: np.ndarray,
             window: np.ndarray,
             bg_val: np.ndarray) -> float:
    """SSIM for RGB normal maps: per-channel SSIM then average."""
    assert img1.ndim == 3 and img2.ndim == 3
    assert img1.shape[2] == 3 and img2.shape[2] == 3

    # Foreground mask is the same for all channels
    mask = _foreground_mask(img1, img2, bg_val)
    if not np.any(mask):
        return 1.0

    ssim_channels = []
    for c in range(3):
        ssim = _ssim_map(img1[:, :, c], img2[:, :, c], window)
        ssim_channels.append(ssim[mask])

    # Average SSIM across channels at each pixel, then mean over foreground
    stacked = np.stack(ssim_channels, axis=0)
    return float(np.mean(np.mean(stacked, axis=0)))


def compute_ssim(img1: np.ndarray, img2: np.ndarray,
                 is_normal_map: bool,
                 mode: Literal["gaussian", "uniform"] = "gaussian") -> float:
    """Compute SSIM between two rendered images.

    Parameters
    ----------
    img1, img2 : (H, W) for depth or (H, W, 3) for normal maps
    is_normal_map : bool
        If True, treat as RGB normal map with background (127.5, 127.5, 127.5).
        If False, treat as depth map with background 255.0.
    mode : "gaussian" | "uniform"
        Window type. Gaussian uses sigma=1.5, uniform uses equal weights.
    """
    if mode == "gaussian":
        window = _gaussian_window()
    elif mode == "uniform":
        window = _uniform_window()
    else:
        raise ValueError(f"Unknown SSIM mode: {mode}")

    if is_normal_map:
        bg = np.array([127.5, 127.5, 127.5], dtype=np.float64)
        return ssim_rgb(img1, img2, window, bg)
    else:
        return ssim_channel(img1, img2, window, 255.0, 255.0)
