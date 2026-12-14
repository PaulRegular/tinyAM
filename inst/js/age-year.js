(function () {
  "use strict";
  const root = document.currentScript.parentElement;
  const panels = root.querySelectorAll(".tam-age-year-panel");
  function resize() {
    panels.forEach(function (panel) {
      if (panel.style.display === "none") return;
      const graph = panel.querySelector(".js-plotly-plot");
      if (!graph || !graph._fullLayout || !window.Plotly) return;
      const width = graph.clientWidth, height = graph.clientHeight;
      if (!width || !height) return;
      if (width === graph._fullLayout.width && height === graph._fullLayout.height) return;
      // flexdashboard sets explicit dimensions, which Plotly.Plots.resize skips.
      Plotly.relayout(graph, {width, height}).catch(console.warn);
    });
  }
  function switchView(view) {
    panels.forEach(function (panel) {
      if (panel.style.display !== "none" && panel.dataset.view !== view) {
        const graph = panel.querySelector(".js-plotly-plot");
        if (graph && graph._fullLayout && graph.querySelector(".slider-container")) {
          Plotly.animate(graph, [null], {mode: "immediate", frame: {duration: 0},
            transition: {duration: 0}}).catch(function () {
              // Cancelling an animation can reject its pending promise.
            });
        }
      }
      panel.style.display = panel.dataset.view === view ? "" : "none";
    });
    requestAnimationFrame(resize);
  }
  HTMLWidgets.addPostRenderHandler(function () {
    panels.forEach(function (panel) {
      const graph = panel.querySelector(".js-plotly-plot");
      if (graph) graph.on("plotly_buttonclicked", function (event) {
        if (event.menu.name === "tam-age-year-view") switchView(event.button.args[0]);
      });
    });
    resize();
  });
  // Dashboard tabs can reveal a plot without a window resize.
  const observer = new ResizeObserver(function () { requestAnimationFrame(resize); });
  observer.observe(root);
})();
