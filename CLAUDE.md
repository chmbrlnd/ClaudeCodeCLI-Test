# Phase Retrieval Demo Project

## Project Overview

This is a hands-on demo of Fourier phase retrieval concepts. The project builds
incrementally through four phases. **Complete each phase fully before moving to
the next.** Each phase produces a standalone Python script that saves output
figures to `outputs/`.

All images are grayscale PNGs in `images/`. Use `cameraman.png` (512×512) as the
default demo image unless told otherwise.

## Dependencies

```
numpy, matplotlib, scikit-image, Pillow, scipy
```

Install with `pip install --break-system-packages` if needed.

## Conventions

- Every script is a standalone `.py` file in the project root.
- Output figures go to `outputs/` (create if missing).
- Use `matplotlib` with `savefig()`, not `plt.show()`.
- Use a consistent figure style: `plt.style.use('default')`, dark-on-light,
  `figsize=(12, 4)` for side-by-side panels, `dpi=150`.
- For log-magnitude display, use `np.log1p(np.abs(...))` to avoid log(0).
- Label every subplot clearly. Include colorbars where appropriate.
- Prefer `numpy.fft.fft2` / `ifft2` with `fftshift` for display.

---

## Phase 1: Fourier Decomposition

**Script:** `phase1_decompose.py`

**Goal:** Load an image, compute its 2D FFT, separate magnitude and phase, and
display them.

**Steps:**

1. Load `images/cameraman.png` as a float64 grayscale array (0–1 range).
2. Compute `F = np.fft.fft2(img)`.
3. Extract `magnitude = np.abs(F)` and `phase = np.angle(F)`.
4. Save a 4-panel figure (`outputs/phase1_decompose.png`):
   - Panel 1: Original image (grayscale).
   - Panel 2: Log-magnitude spectrum (`np.log1p`), shifted (`fftshift`),
     with colorbar.
   - Panel 3: Phase spectrum (shifted), with colorbar, using a cyclic
     colormap (`hsv` or `twilight`).
   - Panel 4: Reconstructed image via `np.fft.ifft2(F)` — should be
     identical to the original (sanity check that the round-trip works).

**Verification:** Panel 4 should be pixel-identical to Panel 1 (max error < 1e-10).

---

## Phase 2: Phase vs. Magnitude — The Oppenheim–Lim Experiment

**Script:** `phase2_swap.py`

**Goal:** Demonstrate that phase carries the structural content of an image by
swapping phase and magnitude between two images.

**Steps:**

1. Load two images: `cameraman.png` and `astronaut.png`. Resize both to the
   same shape if needed (use the smaller common shape, or just crop/pad).
2. Compute FFTs of both: `F_cam`, `F_ast`.
3. Construct two hybrid images:
   - **Hybrid A:** magnitude of cameraman × phase of astronaut → IFFT.
   - **Hybrid B:** magnitude of astronaut × phase of cameraman → IFFT.
4. Save a 2×2 figure (`outputs/phase2_swap.png`):
   - Top-left: cameraman (labeled "Cameraman").
   - Top-right: astronaut (labeled "Astronaut").
   - Bottom-left: Hybrid A (labeled "Mag: Cameraman, Phase: Astronaut").
   - Bottom-right: Hybrid B (labeled "Mag: Astronaut, Phase: Cameraman").
5. The bottom row should make the key point visually obvious: each hybrid
   looks like whichever image donated its **phase**.

**Bonus (optional):** Add a second figure that does the same experiment with
`coins.png` and `text.png`.

---

## Phase 3: Reconstruction from Phase Only and Magnitude Only

**Script:** `phase3_phase_only.py`

**Goal:** Show what happens when you reconstruct an image from phase alone
(setting magnitude to 1) and from magnitude alone (setting phase to 0 or
random).

**Steps:**

1. Load `cameraman.png`, compute `F = fft2(img)`.
2. **Phase-only reconstruction:** construct `F_phase = np.exp(1j * np.angle(F))`
   (unit magnitude, original phase). Invert. Take real part. Rescale to [0, 1]
   for display.
3. **Magnitude-only reconstruction (zero phase):** construct
   `F_mag_zero = np.abs(F)` (original magnitude, zero phase). Invert. Take
   real part. Rescale.
4. **Magnitude-only reconstruction (random phase):** construct
   `F_mag_rand = np.abs(F) * np.exp(1j * np.random.uniform(0, 2*np.pi, F.shape))`.
   Invert. Take real part. Rescale.
5. Save a 4-panel figure (`outputs/phase3_phase_only.png`):
   - Panel 1: Original.
   - Panel 2: Phase-only reconstruction (should show edges/structure).
   - Panel 3: Magnitude + zero phase (should look like a bright blob).
   - Panel 4: Magnitude + random phase (should look like noise).

**Key takeaway to note in the title/caption:** Phase-only retains recognizable
structure. Magnitude-only does not.

---

## Phase 4: Phase Retrieval via Gerchberg–Saxton / Fienup HIO

**Script:** `phase4_retrieval.py`

**Goal:** Recover an image from its Fourier magnitude alone, using an iterative
phase retrieval algorithm. This demonstrates that phase *can* be recovered from
magnitude given a real-space constraint (support + non-negativity).

**Setup:**

- Load `cameraman.png`.
- The **known data** is `magnitude = np.abs(np.fft.fft2(img))`.
- The **real-space constraints** are:
  - Support: the image is zero outside a known region. For the demo, use the
    full image extent (i.e., support = entire array), OR use a tighter mask
    derived by thresholding the original image. Using the full extent is fine
    and standard.
  - Non-negativity: pixel values ≥ 0.

**Algorithm — Hybrid Input–Output (HIO):**

```
Parameters: beta = 0.9, n_iterations = 300

1. Initialize: f = random uniform [0, 1] of same shape as image.
2. For each iteration:
   a. G = fft2(f)
   b. G' = magnitude * exp(1j * angle(G))        # Fourier magnitude constraint
   c. f' = real(ifft2(G'))                        # back to real space
   d. Update f using HIO rule:
      - Where constraints are satisfied (f' >= 0 and inside support):
          f_new = f'
      - Where constraints are violated:
          f_new = f - beta * f'
   e. Record error: ||abs(fft2(f_new)) - magnitude|| / ||magnitude||
3. Final output: f_new
```

**Steps:**

1. Implement HIO as described above.
2. Run for 300 iterations, recording the Fourier-domain error at each step.
3. Save two figures:
   - `outputs/phase4_retrieval.png`: 3-panel figure showing
     (a) original image, (b) HIO reconstruction, (c) difference (amplified).
   - `outputs/phase4_convergence.png`: error vs. iteration (semilogy).
4. Also implement the simpler **Error Reduction (ER)** algorithm as a
   comparison (same as HIO but the violated-constraint update is just
   `f_new = 0`). Run ER for the same number of iterations.
5. Update the convergence plot to show both HIO and ER curves, demonstrating
   that HIO converges faster and escapes stagnation.

**Notes:**
- The reconstruction will match the original up to the trivial ambiguities
  (global phase, translation, conjugate inversion). It may be flipped or
  shifted. That's expected.
- Seed the RNG (`np.random.seed(42)`) for reproducibility.
- If reconstruction quality is poor, try more iterations (up to 2000) or
  multiple random restarts, keeping the best.

---

## General Notes

- If something is unclear, make a reasonable choice and document it in a
  comment.
- Print a brief summary to stdout for each script (e.g., reconstruction error,
  max pixel difference for the sanity check).
- Each script should be runnable independently: `python phase1_decompose.py`.
