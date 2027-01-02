/* Interactive dotted-arrow overview carousel for CytoDxRx docs. */
(function () {
  function initCarousel(root) {
    const slides = Array.from(root.querySelectorAll(".cytodxrx-slide"));
    const stepBtns = Array.from(root.querySelectorAll(".cytodxrx-step-btn"));
    const arrows = Array.from(root.querySelectorAll(".cytodxrx-dotted-arrow"));
    const prevBtns = Array.from(root.querySelectorAll("[data-carousel-prev]"));
    const nextBtns = Array.from(root.querySelectorAll("[data-carousel-next]"));
    if (!slides.length) return;

    let current = 0;

    function goTo(target) {
      const n = slides.length;
      const next = ((target % n) + n) % n;
      slides.forEach((slide, idx) => {
        slide.classList.toggle("is-active", idx === next);
        slide.classList.toggle("is-prev", idx < next);
        slide.setAttribute("aria-hidden", idx === next ? "false" : "true");
      });
      stepBtns.forEach((btn, idx) => {
        btn.classList.toggle("is-active", idx === next);
        btn.classList.toggle("is-done", idx < next);
        btn.setAttribute("aria-current", idx === next ? "step" : "false");
      });
      arrows.forEach((arrow, idx) => {
        arrow.classList.toggle("is-done", idx < next);
        arrow.classList.toggle("is-next", idx === next);
      });
      current = next;
    }

    prevBtns.forEach((btn) => btn.addEventListener("click", () => goTo(current - 1)));
    nextBtns.forEach((btn) => btn.addEventListener("click", () => goTo(current + 1)));
    stepBtns.forEach((btn, idx) => btn.addEventListener("click", () => goTo(idx)));

    root.addEventListener("keydown", (event) => {
      if (event.key === "ArrowRight") {
        event.preventDefault();
        goTo(current + 1);
      } else if (event.key === "ArrowLeft") {
        event.preventDefault();
        goTo(current - 1);
      }
    });

    let touchStartX = null;
    root.addEventListener(
      "touchstart",
      (event) => {
        touchStartX = event.changedTouches[0].clientX;
      },
      { passive: true }
    );
    root.addEventListener(
      "touchend",
      (event) => {
        if (touchStartX === null) return;
        const dx = event.changedTouches[0].clientX - touchStartX;
        touchStartX = null;
        if (Math.abs(dx) > 40) {
          goTo(dx < 0 ? current + 1 : current - 1);
        }
      },
      { passive: true }
    );

    goTo(0);
  }

  document.addEventListener("DOMContentLoaded", () => {
    document.querySelectorAll(".cytodxrx-carousel").forEach(initCarousel);
  });
})();
