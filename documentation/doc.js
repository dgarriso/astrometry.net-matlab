// "expand all" / "collapse all" for the argument panels of one section.
function toggleAll(a) {
  var panels = a.closest("section").querySelectorAll("details.arg");
  var open = a.textContent === "expand all";
  panels.forEach(function (d) { d.open = open; });
  a.textContent = open ? "collapse all" : "expand all";
  return false;
}
// Open the argument panel a link points to (e.g. solveImage.html#nv_Depth).
function openTarget() {
  var id = decodeURIComponent(location.hash.slice(1));
  var el = id && document.getElementById(id);
  if (el && el.tagName === "DETAILS") { el.open = true; el.scrollIntoView(); }
}
window.addEventListener("hashchange", openTarget);
window.addEventListener("DOMContentLoaded", openTarget);
