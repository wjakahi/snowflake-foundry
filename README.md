# Snowflake Foundry

Grow snowflakes in your browser. Ice crystals spread live across a hexagonal grid from a field of water vapor. Pick a crystal shape or adjust the physics with sliders, then collect the flakes you like.

**Try it:** https://wjakahi.github.io/snowflake-foundry/

## How it works

The simulation follows Clifford A. Reiter's cellular model of snow crystal growth ("A local cellular model for snow crystal growth," *Chaos, Solitons & Fractals*, 2005):

- Each hexagonal cell holds some water. A cell that reaches 1 turns to ice.
- Cells that touch ice keep their water and gain a little extra each step (γ).
- All other cells pass vapor evenly to their neighbours (α), drawing on a humid background (β).

A small amount of random noise in the starting air breaks the perfect six-fold symmetry, so no two flakes come out the same.

## Run locally

No build step and no dependencies. Keep `index.html` and `sim.js` in the same folder and open `index.html` in a browser.

## Files

- `index.html`: the page, its styles, the rendering and the controls
- `sim.js`: the simulation core, which also loads in Node (`require('./sim.js')`)
