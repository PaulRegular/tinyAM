const assert = require("assert");
const fs = require("fs");
const vm = require("vm");

// flexdashboard supplies fixed pixel sizes. A hidden view keeps the old size.
const panels = ["annual", "profile"].map(view => {
  const graph = {
    clientWidth: 700, clientHeight: 400, _fullLayout: {width: 700, height: 400},
    on(event, callback) { this.click = callback; }, querySelector() { return null; }
  };
  return {dataset: {view}, style: {display: view === "annual" ? "" : "none"},
    graph, querySelector() { return graph; }};
});
const [annual, profile] = panels.map(panel => panel.graph);
const Plotly = {
  async relayout(graph, size) { Object.assign(graph._fullLayout, size); }
};
let resize;
vm.runInNewContext(fs.readFileSync(process.argv[2], "utf8"), {
  document: {currentScript: {parentElement: {querySelectorAll: () => panels}}},
  window: {Plotly}, Plotly, console,
  HTMLWidgets: {addPostRenderHandler: fn => fn()},
  requestAnimationFrame: fn => fn(),
  ResizeObserver: class { constructor(fn) { resize = fn; } observe() {} }
});
const select = view => ({menu: {name: "tam-age-year-view"}, button: {args: [view]}});
annual.click(select("profile"));
annual.clientWidth = profile.clientWidth = 500;
resize();
assert.strictEqual(profile._fullLayout.width, 500);
assert.strictEqual(annual._fullLayout.width, 700);
profile.click(select("annual"));
assert.strictEqual(annual._fullLayout.width, 500);
