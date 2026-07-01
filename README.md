# 4 Point Coupler Synthesis Tool

A web-based engineering tool for synthesizing four-bar linkages using the Point Position Reduction (PPR) method. Built for ME 252.

## Features

- **Interactive Canvas**: Place and drag 4 precision points (C1-C4) to instantly re-synthesize linkages. Middle/Right click to pan, scroll to zoom.
- **Parametric Controls**: Adjust the Rocker Ground ($H_R$) position, Crank Ground ($H_c$) position, and specific reduction pairs (e.g. $C_1$ & $C_3$).
- **Branching**: Auto-computes all possible linkage configurations for the given points. Easily preview different Grashof and Non-Grashof topologies in the UI.
- **Animation**: Real-time coupler curve drawing with crank and rocker oscillation tracking. Adjustable playback speed and manual crank angle control.

## How to Use

1. Open `index.html` in a browser.
2. Click on the grid to place the 4 precision points ($C_1$ through $C_4$).
3. Use the **Design** tab to adjust parameters ($R$, $r$, $tH_R$, $tH_C$) or change the reduction pair.
4. If multiple valid branches exist, click through them at the bottom of the **Points** tab to preview different topologies.
5. Use the floating bar in the bottom-left to play the mechanism animation or manually adjust the crank angle.
6. Use the **View** tab to toggle visibility of grid snapping, construction lines, UI labels, and the coupler curve.

**Shortcuts**:
- `Spacebar`: Play/Pause animation
- `F`: Fit linkage to view
- `Backspace` / `Del`: Reset completely

## Architecture

- `app.js`: Core geometric engine (vector operations, circle-circle intersections, rigid transformations, forward kinematics) and canvas rendering.
- `index.html`: UI layout overlay structure.
- `style.css`: UI styling and animations.

No backend or local server is required.
