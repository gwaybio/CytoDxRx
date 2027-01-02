/* Minimalist overview slide carousel for CytoDxRx docs. */
(function () {
  function initCarousel(root) {
    const slides = Array.from(root.querySelectorAll(".cytodxrx-slide"));
    const dots = Array.from(root.querySelectorAll(".cytodxrx-dot"));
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
      dots.forEach((dot, idx) => {
        dot.classList.toggle("is-active", idx === next);
        dot.setAttribute("aria-current", idx === next ? "step" : "false");
      });
      current = next;
    }

    prevBtns.forEach((btn) => btn.addEventListener("click", () => goTo(current - 1)));
    nextBtns.forEach((btn) => btn.addEventListener("click", () => goTo(current + 1)));
    dots.forEach((dot, idx) => dot.addEventListener("click", () => goTo(idx)));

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
