# CytoDxRx

```{include} ../README.md
---
start-after: </picture>
end-before: <!-- overview-gif-start -->
relative-docs: docs/
relative-images:
---
```

```{raw} html
<div class="cytodxrx-carousel" tabindex="0" role="region" aria-roledescription="carousel" aria-label="CytoDxRx 5-step walkthrough">
  <div class="cytodxrx-carousel-stage">
    <figure class="cytodxrx-slide is-active" aria-hidden="false">
      <img src="_static/overview_slides/slide_0.png" alt="Step 0: The problem — well position and confluence bias on a 384-well plate">
    </figure>
    <figure class="cytodxrx-slide" aria-hidden="true">
      <img src="_static/overview_slides/slide_1.png" alt="Step 1: Inspect design separability from platemaps before touching features">
    </figure>
    <figure class="cytodxrx-slide" aria-hidden="true">
      <img src="_static/overview_slides/slide_2.png" alt="Step 2: Discover and fit technical artifacts sequentially with permutation tests">
    </figure>
    <figure class="cytodxrx-slide" aria-hidden="true">
      <img src="_static/overview_slides/slide_3.png" alt="Step 3: Human review gate — approve entries in correction_plan.yaml">
    </figure>
    <figure class="cytodxrx-slide" aria-hidden="true">
      <img src="_static/overview_slides/slide_4.png" alt="Step 4: Apply approved per-well shifts while preserving compound biology">
    </figure>
    <button type="button" class="cytodxrx-edge-btn cytodxrx-edge-prev" data-carousel-prev aria-label="Previous step">&#8249;</button>
    <button type="button" class="cytodxrx-edge-btn cytodxrx-edge-next" data-carousel-next aria-label="Next step">&#8250;</button>
  </div>
  <div class="cytodxrx-dots" role="tablist" aria-label="Walkthrough steps">
    <button type="button" class="cytodxrx-dot is-active" aria-current="step" aria-label="Step 0: Problem"></button>
    <button type="button" class="cytodxrx-dot" aria-label="Step 1: Inspect"></button>
    <button type="button" class="cytodxrx-dot" aria-label="Step 2: Discover"></button>
    <button type="button" class="cytodxrx-dot" aria-label="Step 3: Review"></button>
    <button type="button" class="cytodxrx-dot" aria-label="Step 4: Apply"></button>
  </div>
</div>
```

```{include} ../README.md
---
start-after: <!-- overview-gif-end -->
relative-docs: docs/
relative-images:
---
```

```{toctree}
:hidden:
:caption: Guide

examples
inputs
scope
concepts
artifacts
corrections
statistics
benchmark
calibration
design
plan-file
report
correction-tables
single-cells
```

```{toctree}
:hidden:
:caption: Reference

cli
python-api
invariants
glossary
contributing
```
