// Linked views of the figures of ggiraph of som_girafe() (#148): the units
// (the elements whose data-id is a unit) select their observations in the
// group of crosstalk of `link`, and show the observations selected in any
// view of the group, without shiny.
//
// ggiraph keeps its own selection inside its script, which only shiny
// reads: its selection stays off (see som_girafe_options()), and this
// script handles the clicks (and the taps) itself. A click on a unit adds
// its observations to the selection, or removes them when they are all
// selected; the units whose observations are all selected are marked
// (class "yasomi-selected"), those with some of them selected outlined
// (class "yasomi-partial"), in every panel. A button clears the selection;
// with groups, a menu selects the observations of a group, and shows the
// group whose observations are selected. Both go on the line of the toolbar
// of ggiraph, on its left. The editor of the groups (girafe-editor.js)
// changes the groups of the menu by el.yasomiLink.setGroups().
//
// `data` (from htmlwidgets::onRender()): `group`, the name of the group of
// crosstalk; `keys`, the keys of the observations of each unit (from 1);
// `labels` and `groups`, the labels of the groups of the menu and the group
// of each unit (null for none), or nothing.
function(el, x, data) {
  if (el.yasomiLink) {
    return;
  }
  // jsonlite writes a vector of length one as a scalar
  function asArray(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value : [value];
  }

  var style = "yasomi-girafe-link";
  if (!document.getElementById(style)) {
    var sheet = document.createElement("style");
    sheet.id = style;
    sheet.textContent = [
      ".yasomi-selected { stroke: #000000 !important;",
      "  stroke-opacity: 1 !important; stroke-width: 2.5px !important;",
      "  fill: #FFFFFF !important; fill-opacity: 0.45 !important; }",
      "circle.yasomi-selected { fill: #000000 !important;",
      "  fill-opacity: 1 !important; stroke: #FFFFFF !important;",
      "  stroke-width: 1px !important; }",
      ".yasomi-partial { stroke: #000000 !important;",
      "  stroke-opacity: 1 !important; stroke-width: 2px !important;",
      "  stroke-dasharray: 4 3 !important; }",
      ".yasomi-girafe-controls { float: left; text-align: left;",
      "  font: 13px 'Open Sans', verdana, arial, sans-serif; }",
      ".yasomi-girafe-controls button, .yasomi-girafe-controls select {",
      "  font: inherit; margin: 2px 6px 2px 0; padding: 2px 8px; }",
      "@media (pointer: coarse) {",
      "  .yasomi-girafe-controls button, .yasomi-girafe-controls select {",
      "    padding: 6px 10px; } }"
    ].join("\n");
    document.head.appendChild(sheet);
  }

  var keys = asArray(data.keys).map(asArray);
  var labels = asArray(data.labels);
  var unitGroups = asArray(data.groups);
  var handle = new crosstalk.SelectionHandle(data.group);
  var selected = {};

  // the unit of an element of the figure, or null
  function unitOf(node) {
    var element = node && node.closest ? node.closest("[data-id]") : null;
    if (!element || !el.contains(element)) {
      return null;
    }
    var unit = Number(element.getAttribute("data-id"));
    return unit >= 1 && unit <= keys.length && unit === Math.floor(unit) ?
      unit : null;
  }

  // the keys of the observations of a group of the menu
  function groupKeys(label) {
    var found = [];
    unitGroups.forEach(function(group, u) {
      if (group === label) {
        found = found.concat(keys[u]);
      }
    });
    return found;
  }

  var controls = document.createElement("div");
  controls.className = "yasomi-girafe-controls";
  var clear = document.createElement("button");
  clear.type = "button";
  clear.className = "yasomi-girafe-clear";
  clear.textContent = "Clear the selection";
  clear.addEventListener("click", function() {
    // crosstalk's clear() sends undefined, which plotly rejects
    handle.set(null);
  });
  controls.appendChild(clear);
  // the menu of the groups, hidden without groups
  var menu = document.createElement("select");
  menu.className = "yasomi-girafe-groups";
  menu.setAttribute("aria-label", "Select the observations of a group");
  var fillMenu = function() {
    while (menu.firstChild) {
      menu.removeChild(menu.firstChild);
    }
    var none = document.createElement("option");
    none.value = "";
    none.textContent = "no group";
    menu.appendChild(none);
    labels.forEach(function(label) {
      var option = document.createElement("option");
      option.value = String(label);
      option.textContent = "group " + label;
      menu.appendChild(option);
    });
    menu.style.display = labels.length > 0 ? "" : "none";
  };
  fillMenu();
  menu.addEventListener("change", function() {
    var chosen = groupKeys(menu.value);
    handle.set(menu.value === "" || chosen.length === 0 ? null : chosen);
  });
  controls.appendChild(menu);
  var toolbar = el.querySelector(".ggiraph-toolbar");
  if (toolbar && toolbar.parentNode) {
    toolbar.parentNode.insertBefore(controls, toolbar);
  } else {
    el.insertBefore(controls, el.firstChild);
  }

  // the marks of the units, the button and the menu after a change of the
  // selection
  function show() {
    var counts = keys.map(function(unitKeys) {
      return unitKeys.filter(function(key) {
        return selected[key];
      }).length;
    });
    el.querySelectorAll("[data-id]").forEach(function(node) {
      var unit = unitOf(node);
      var n = unit === null ? 0 : keys[unit - 1].length;
      var k = unit === null ? 0 : counts[unit - 1];
      node.classList.toggle("yasomi-selected", n > 0 && k === n);
      node.classList.toggle("yasomi-partial", k > 0 && k < n);
    });
    var any = Object.keys(selected).length > 0;
    clear.disabled = !any;
    // the group whose observations are exactly those selected
    var value = "";
    labels.forEach(function(label) {
      var chosen = groupKeys(String(label));
      var same = any && chosen.length === Object.keys(selected).length &&
        chosen.every(function(key) {
          return selected[key];
        });
      if (same) {
        value = String(label);
      }
    });
    menu.value = value;
  }
  function receive(value) {
    selected = {};
    asArray(value).forEach(function(key) {
      selected[key] = true;
    });
    show();
  }
  handle.on("change", function(event) {
    receive(event.value);
  });

  // a click (or a tap) on a unit adds or removes its observations
  el.addEventListener("click", function(event) {
    var unit = unitOf(event.target);
    if (unit === null || keys[unit - 1].length === 0) {
      return;
    }
    var unitKeys = keys[unit - 1];
    var all = unitKeys.every(function(key) {
      return selected[key];
    });
    var next = Object.assign({}, selected);
    unitKeys.forEach(function(key) {
      if (all) {
        delete next[key];
      } else {
        next[key] = true;
      }
    });
    var chosen = Object.keys(next);
    handle.set(chosen.length > 0 ? chosen : null);
  });

  receive(handle.value);
  el.yasomiLink = {
    selected: function() {
      return Object.keys(selected);
    },
    // the group of each unit (null for none) and the names of the groups,
    // in the order of the menu
    setGroups: function(groupOf, names) {
      unitGroups = asArray(groupOf).slice();
      labels = asArray(names).slice();
      fillMenu();
      show();
    },
    handle: handle
  };
}
