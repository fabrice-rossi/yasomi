// Editor of the groups of the units of the figures of ggiraph of
// som_girafe(edit_groups = TRUE) (#148). Three layers of the figure, under
// the units, draw the groups: every side between neighbouring units (lines
// with an attribute yasomi_side, the index of the side, from 1), shown
// between two groups or between a group and a unit of no group; markers of
// the colours of the groups (circles with an attribute yasomi_unit, the
// unit); and rings around the units selected (yasomi_ring). `data` (from
// htmlwidgets::onRender()) gives the units of each side, in from and to, and
// the groups the editor starts from: the group of each unit in labels (null
// for none), their names in groups, their colours in colours, the colours of
// new groups in palette, and insert, whether the tooltips give the groups.
//
// The panel, the state and the actions are those of the editor of
// som_plotly(), in editor-core.js, inlined by R at the line "// @include
// editor-core.js". The panel lies on the left of the figure, or below it
// when the figure is narrow. A click (or a tap) on a unit selects it, or
// unselects it; in the mode of the button "Rectangle", a drag adds the units
// of a rectangle to the selection. Each change redraws the borders and the
// markers, writes the groups in the tooltips (the title attributes of the
// units, escaped twice: ggiraph decodes them once more) and in the menu of
// the groups of the linked views (girafe-link.js). el.yasomiEditor gives the
// state of the editor and its actions, for checks, with select(units), which
// selects units (from 1). This function is called by htmlwidgets::onRender()
// when the figure is drawn.
function(el, x, data) {
  if (el.yasomiEditor) {
    return;
  }
  var setup = data;
  var selectHint = "Select units first: click them, or drag a rectangle " +
    "after the button Rectangle.";
  // @include editor-core.js

  // the elements of the figure: the units (data-id), the sides, the markers
  // and the rings, by index
  var figure = el.querySelector("[data-id]");
  figure = figure ? figure.ownerSVGElement : el.querySelector("svg");
  var size = asArray(setup.labels).length;
  var byIndex = function(attribute, length) {
    var found = [];
    for (var i = 0; i < length; i++) {
      found.push([]);
    }
    el.querySelectorAll("[" + attribute + "]").forEach(function(node) {
      var i = Number(node.getAttribute(attribute)) - 1;
      if (i >= 0 && i < length) {
        found[i].push(node);
      }
    });
    return found;
  };
  var from = asArray(setup.from).map(Number);
  var to = asArray(setup.to).map(Number);
  var sideNodes = byIndex("yasomi_side", from.length);
  var markerNodes = byIndex("yasomi_unit", size);
  var ringNodes = byIndex("yasomi_ring", size);
  var unitOf = function(node) {
    var element = node && node.closest ? node.closest("[data-id]") : null;
    if (!element || !el.contains(element)) {
      return null;
    }
    var unit = Number(element.getAttribute("data-id"));
    return unit >= 1 && unit <= size && unit === Math.floor(unit) ?
      unit : null;
  };

  // the panel, on the left of the figure or below it
  var container = figure;
  while (container && container.parentNode !== el) {
    container = container.parentNode;
  }
  panel.style.position = "static";
  panel.style.maxHeight = "none";
  panel.style.flex = "0 0 190px";
  el.insertBefore(panel, el.firstChild);
  el.style.display = "flex";
  el.style.alignItems = "flex-start";
  el.style.gap = "6px";
  if (container) {
    container.style.flex = "1 1 auto";
    container.style.minWidth = "0";
  }
  var docked = null;
  var dock = function(below) {
    if (below === docked) {
      return;
    }
    docked = below;
    el.style.flexDirection = below ? "column" : "row";
    el.style.alignItems = below ? "stretch" : "flex-start";
    panel.style.order = below ? "1" : "0";
    panel.style.flex = below ? "none" : "0 0 190px";
    panel.style.width = below ? "auto" : "190px";
  };
  var place = function() {
    dock(el.getBoundingClientRect().width < 560);
  };
  place();
  window.addEventListener("resize", place);

  // the units selected
  var chosen = {};
  var selection = function() {
    return Object.keys(chosen).map(Number).sort(function(a, b) {
      return a - b;
    });
  };
  var showSelection = function() {
    var units = selection().length;
    selected.textContent = units === 0 ? "No unit selected" :
      units + (units === 1 ? " unit selected" : " units selected");
    ringNodes.forEach(function(nodes, u) {
      nodes.forEach(function(node) {
        node.setAttribute("stroke", "#000000");
        node.setAttribute("stroke-width", "2");
        node.setAttribute("stroke-opacity", chosen[u] ? "1" : "0");
      });
    });
    buttons.unselect.disabled = units === 0;
  };
  var select = function(units, add) {
    if (!add) {
      chosen = {};
    }
    units.forEach(function(unit) {
      chosen[unit - 1] = true;
    });
    showSelection();
  };
  var tools = row(body);
  body.insertBefore(tools, actions);
  addButton(tools, "rectangle", "Rectangle",
    "Select the units of a rectangle, drawn by a drag on the map",
    function() {
      rectangle(!drawing);
    });
  addButton(tools, "unselect", "Unselect", "Unselect all the units",
    function() {
      select([], false);
    });
  // a click on a unit selects it, or unselects it
  var swallow = false;
  el.addEventListener("click", function(event) {
    if (swallow) {
      swallow = false;
      event.stopPropagation();
    }
  }, true);
  el.addEventListener("click", function(event) {
    var unit = unitOf(event.target);
    if (unit === null) {
      return;
    }
    if (chosen[unit - 1]) {
      delete chosen[unit - 1];
    } else {
      chosen[unit - 1] = true;
    }
    showSelection();
  });

  // the rectangle mode: a drag on the map draws a rectangle, whose units
  // (those of an element whose centre is in it) join the selection; the
  // drag neither moves the zoomed map nor scrolls the page
  var drawing = false;
  var start = null;
  var box = make("div",
    "position: fixed; border: 1px dashed #000000; z-index: 1002;" +
    "background: rgba(0, 0, 0, 0.08); pointer-events: none; display: none;");
  document.body.appendChild(box);
  var rectangle = function(on) {
    drawing = on;
    buttons.rectangle.style.fontWeight = on ? "bold" : "";
    buttons.rectangle.setAttribute("aria-pressed", on ? "true" : "false");
    if (figure) {
      figure.style.touchAction = on ? "none" : "";
      figure.style.cursor = on ? "crosshair" : "";
    }
  };
  var inFigure = function(event) {
    return figure && figure.contains(event.target);
  };
  ["mousedown", "touchstart", "dblclick"].forEach(function(type) {
    el.addEventListener(type, function(event) {
      if (drawing && inFigure(event)) {
        event.stopPropagation();
      }
    }, true);
  });
  var corners = function(event) {
    return {
      left: Math.min(start.x, event.clientX),
      right: Math.max(start.x, event.clientX),
      top: Math.min(start.y, event.clientY),
      bottom: Math.max(start.y, event.clientY)
    };
  };
  el.addEventListener("pointerdown", function(event) {
    if (!drawing || !inFigure(event) || event.button > 0) {
      return;
    }
    event.preventDefault();
    event.stopPropagation();
    start = {x: event.clientX, y: event.clientY, id: event.pointerId};
    try {
      figure.setPointerCapture(event.pointerId);
    } catch (error) {
      // the drag goes on without the capture
    }
  }, true);
  el.addEventListener("pointermove", function(event) {
    if (start === null || event.pointerId !== start.id) {
      return;
    }
    var at = corners(event);
    box.style.left = at.left + "px";
    box.style.top = at.top + "px";
    box.style.width = (at.right - at.left) + "px";
    box.style.height = (at.bottom - at.top) + "px";
    box.style.display = "";
  }, true);
  var finish = function(event) {
    if (start === null || event.pointerId !== start.id) {
      return;
    }
    var at = corners(event);
    start = null;
    box.style.display = "none";
    if (at.right - at.left < 4 && at.bottom - at.top < 4) {
      // a click, which selects its unit
      return;
    }
    swallow = true;
    setTimeout(function() {
      swallow = false;
    }, 0);
    var units = {};
    el.querySelectorAll("[data-id]").forEach(function(node) {
      var unit = unitOf(node);
      var bounds = node.getBoundingClientRect();
      var cx = (bounds.left + bounds.right) / 2;
      var cy = (bounds.top + bounds.bottom) / 2;
      if (unit !== null && cx >= at.left && cx <= at.right &&
          cy >= at.top && cy <= at.bottom) {
        units[unit] = true;
      }
    });
    select(Object.keys(units).map(Number), true);
  };
  el.addEventListener("pointerup", finish, true);
  el.addEventListener("pointercancel", finish, true);

  // the groups in the tooltips, after ", group " in the line below their
  // title, "<b>Unit i</b>", as plotly-groups.js writes them
  var decoder = document.createElement("textarea");
  var decode = function(text) {
    decoder.innerHTML = text;
    return decoder.value;
  };
  var escape = function(text) {
    return String(text).replace(/&/g, "&amp;").replace(/</g, "&lt;")
      .replace(/>/g, "&gt;").replace(/"/g, "&quot;").replace(/'/g, "&#39;");
  };
  var title = /<b>Unit (\d+)<\/b><br>/;
  var withGroup = function(text, labels) {
    var unit = title.exec(text);
    if (unit === null) {
      return text;
    }
    var begin = unit.index + unit[0].length;
    var end = text.indexOf("<br>", begin);
    var close = text.indexOf("</div>", begin);
    if (end < 0 || (close >= 0 && close < end)) {
      end = close >= 0 ? close : text.length;
    }
    var line = text.slice(begin, end);
    var at = line.indexOf(", group ");
    if (at < 0 && !insert) {
      return text;
    }
    if (at >= 0) {
      line = line.slice(0, at);
    }
    var label = labels[Number(unit[1]) - 1];
    if (label !== null && label !== undefined) {
      line += ", group " + escape(label);
    }
    return text.slice(0, begin) + line + text.slice(end);
  };
  var tooltips = function(labels) {
    el.querySelectorAll("[data-id][title]").forEach(function(node) {
      var text = decode(node.getAttribute("title"));
      var changed = withGroup(text, labels);
      if (changed !== text) {
        node.setAttribute("title", escape(changed));
      }
    });
  };

  // the drawing of the groups
  var draw = function() {
    var labels = state.labels;
    for (var j = 0; j < from.length; j++) {
      var a = labels[from[j] - 1];
      var b = labels[to[j] - 1];
      var shown = a === null || b === null ? (a === null) !== (b === null) :
        a !== b;
      sideNodes[j].forEach(function(node) {
        node.setAttribute("stroke-opacity", shown ? "1" : "0");
      });
    }
    markerNodes.forEach(function(nodes, u) {
      var label = labels[u];
      nodes.forEach(function(node) {
        var none = label === null;
        node.setAttribute("fill", none ? "none" : state.colours[label]);
        node.setAttribute("fill-opacity", none ? "0" : "1");
        node.setAttribute("stroke", none ? "none" : "#FFFFFF");
        node.setAttribute("stroke-width", "1.2");
        node.setAttribute("stroke-opacity", none ? "0" : "1");
      });
    });
    tooltips(labels);
    if (el.yasomiLink && el.yasomiLink.setGroups) {
      el.yasomiLink.setGroups(labels, state.groups);
    }
    showList();
    return Promise.resolve();
  };

  state = copyState(base);
  editor.dock = dock;
  editor.select = function(units) {
    select(asArray(units).map(Number), false);
  };
  editor.selected = function() {
    return selection().map(function(u) {
      return u + 1;
    });
  };
  editor.rectangle = rectangle;
  el.yasomiEditor = editor;
  showSelection();
  draw();
}
