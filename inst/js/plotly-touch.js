// Touch screens (#147). plotly.js is designed for a mouse: a tap emits
// plotly_click but no plotly_hover, so that no tooltip shows; a swipe over
// a figure zooms it or selects a box instead of scrolling the page; and a
// tap on a button of a long dropdown menu (in a scroll box) is lost.
//
// plotly.js also takes a tap for a double click, which resets the axes and
// clears the selection of plotly::highlight(): it clicks itself at the end
// of a tap, and counted the mouse events of the browser as a second click.
// They are cancelled on its drag layers.
//
// Whatever the device, a tap with a finger (the pointer type of its
// pointerdown event) shows the tooltip of the point tapped, by the hover
// that plotly.js makes for a mouse at the same place (Plotly.Fx.hover()
// with the event of the tap), which emits plotly_hover for the tooltips
// drawn by plotly-tooltips.js; a tap on the tooltip, a second tap on the
// same point, or a tap out of the figure, hides it (the tooltips let the
// events through, to the point under them: the touchstart of a tap on a
// tooltip is stopped). On a linked map, the tap also adds the observations
// of the unit to the selection of crosstalk, or removes them when they are
// all selected (the trace of the linked observations carries their keys in key
// and their units in meta.units, the traces of the tooltips the unit of
// each point in meta.unit_of); the figure emits yasomi_unit_tap, with the
// unit, for the editor of the groups (plotly-editor.js).
//
// On a device whose main pointer is a finger ((pointer: coarse)), the
// figures in two dimensions have no drag mode, so that a swipe scrolls the
// page: the zoom, the pan and the box selection of the toolbar act for one
// gesture, after which the drag mode is reset. A double tap resets the
// axes and emits plotly_deselect, which clears the selections (that of
// plotly::highlight(), the units of the editor) as a double click in the
// select mode of plotly.js. Their dropdown menus are
// replaced by select elements above the figure (the picker of the system):
// choosing an item runs its button, sets the active item of the hidden menu
// and emits plotly_buttonclicked, as plotly.js does, for the scripts that
// handle the menus (plotly-groups.js, plotly-highlight.js); the select
// elements follow the changes of the menus (their items, the active one).
// The annotation named after a menu, its title, is hidden with it.
//
// This function is called by htmlwidgets::onRender() when the figure is
// drawn.
function(el, x) {
  if (el.yasomiTouch) {
    return;
  }
  var coarse = typeof window.matchMedia === "function" &&
    window.matchMedia("(pointer: coarse)").matches;
  var asArray = function(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value : [value];
  };
  // the pointer of the last gesture, and whether it was a double tap
  // (see below)
  var pointer = "mouse";
  var down = null;
  var doubled = false;
  el.addEventListener("pointerdown", function(event) {
    pointer = event.pointerType;
    down = event;
    doubled = false;
  }, true);
  // plotly.js clicks itself at the end of a tap on its drag layers (the
  // plot area, the axes): the mouse events that the browser sends after the
  // touch events made a second click, hence a double click
  el.addEventListener("touchend", function(event) {
    var target = event.target;
    var drag = target && target.classList && target.classList.contains("drag");
    if (drag && event.cancelable) {
      event.preventDefault();
    }
  }, {capture: true, passive: false});

  // the tooltips
  var shown = null;
  // without the target of an event, Fx.unhover() emits no plotly_unhover,
  // which hides the boxes of plotly-tooltips.js
  var hide = function() {
    if (shown !== null) {
      shown = null;
      Plotly.Fx.unhover(el, {target: el});
    }
  };
  var show = function(point) {
    var key = point.curveNumber + ":" + point.pointNumber;
    if (shown === key) {
      hide();
      return;
    }
    shown = key;
    // the hover of the event of the tap, as that of a mouse at the finger:
    // given points, Fx.hover() emits no plotly_hover, which the boxes of
    // plotly-tooltips.js need. The click of plotly.js has hovered the same
    // point silently: a hover emits plotly_hover only when the point
    // changes, hence the unhover (silent without the target of an event)
    Plotly.Fx.unhover(el);
    Plotly.Fx.hover(el, down, point.xaxis._id + point.yaxis._id);
  };
  document.addEventListener("pointerdown", function(event) {
    if (!el.contains(event.target)) {
      hide();
    }
  }, true);
  // plotly.js emits plotly_click for the second tap of a double tap too,
  // after plotly_doubleclick (and the reset of the axes): that click is
  // ignored, until the next gesture
  el.on("plotly_doubleclick", function() {
    doubled = true;
    hide();
  });
  // the tooltips shown: plotly's labels and the boxes of plotly-tooltips.js
  var tooltips = function() {
    var shownBoxes = Array.prototype.filter.call(
      el.querySelectorAll(".yasomi-tooltip"), function(box) {
        return box.style.display !== "none";
      });
    return Array.prototype.slice.call(
      el.querySelectorAll(".hoverlayer .hovertext")).concat(shownBoxes);
  };
  el.addEventListener("touchstart", function(event) {
    if (event.touches.length !== 1) {
      return;
    }
    var touch = event.touches[0];
    var boxes = tooltips();
    var hit = boxes.some(function(box) {
      var rect = box.getBoundingClientRect();
      return touch.clientX >= rect.left && touch.clientX <= rect.right &&
        touch.clientY >= rect.top && touch.clientY <= rect.bottom;
    });
    if (!hit) {
      return;
    }
    // neither plotly.js nor the mouse events of the browser see the tap
    event.stopPropagation();
    if (event.cancelable) {
      event.preventDefault();
    }
    shown = null;
    Plotly.Fx.unhover(el, {target: el});
    boxes.forEach(function(box) {
      if (box.classList.contains("yasomi-tooltip")) {
        box.style.display = "none";
      }
    });
  }, {capture: true, passive: false});

  // the observations of the units of a linked map
  var linked = null;
  el.data.forEach(function(trace) {
    if (trace.set && trace.key && trace.meta && trace.meta.units) {
      linked = trace;
    }
  });
  var handle = null;
  var unitOf = function(point) {
    var trace = el.data[point.curveNumber];
    var units = asArray(trace && trace.meta && trace.meta.unit_of);
    var unit = units.length === 1 ? units[0] : units[point.pointNumber];
    return unit === null || unit === undefined ? null : Number(unit);
  };
  var toggle = function(unit) {
    if (linked === null || !window.crosstalk) {
      return;
    }
    var units = asArray(linked.meta.units);
    var keys = asArray(linked.key);
    var chosen = [];
    for (var i = 0; i < keys.length; i++) {
      if (Number(units[i]) === unit) {
        chosen.push(String(keys[i]));
      }
    }
    if (chosen.length === 0) {
      return;
    }
    handle = handle || new crosstalk.SelectionHandle(linked.set);
    var selected = {};
    asArray(handle.value).forEach(function(key) {
      selected[String(key)] = true;
    });
    var all = chosen.every(function(key) {
      return selected[key];
    });
    chosen.forEach(function(key) {
      if (all) {
        delete selected[key];
      } else {
        selected[key] = true;
      }
    });
    var next = Object.keys(selected);
    // null clears the selection (see plotly-groups.js)
    handle.set(next.length > 0 ? next : null);
  };
  el.on("plotly_click", function(data) {
    var point = data && data.points && data.points[0];
    // the scenes in three dimensions handle their taps themselves
    if (pointer !== "touch" || doubled || !point || !point.xaxis ||
      !point.yaxis) {
      return;
    }
    var unit = unitOf(point);
    if (unit !== null) {
      // the editor reads its selection before that of crosstalk changes
      el.emit("yasomi_unit_tap", {unit: unit});
      toggle(unit);
    }
    show(point);
  });

  if (!coarse) {
    el.yasomiTouch = {coarse: false};
    return;
  }

  // no drag mode on the figures in two dimensions
  var flat = !el._fullLayout.scene && !el._fullLayout.geo &&
    !el._fullLayout.mapbox;
  var resetDrag = function() {
    if (el._fullLayout.dragmode !== false) {
      Plotly.relayout(el, {dragmode: false});
    }
  };
  if (flat) {
    resetDrag();
    el.on("plotly_relayout", function(event) {
      var gesture = Object.keys(event || {}).some(function(name) {
        return /^[xy]axis\d*\.(range|autorange)/.test(name);
      });
      if (gesture) {
        resetDrag();
      }
    });
    el.on("plotly_selected", resetDrag);
    el.on("plotly_doubleclick", function() {
      el.emit("plotly_deselect", null);
    });
  }

  // the dropdown menus as select elements
  var labels = {
    "yasomi-components": "Variable",
    "yasomi-groups": "Select",
    "yasomi-variables": "Highlight"
  };
  var menus = el.layout.updatemenus || [];
  var replaced = [];
  menus.forEach(function(menu, m) {
    var dropdown = menu.type === undefined || menu.type === "dropdown";
    if (dropdown && menu.visible !== false && asArray(menu.buttons).length) {
      replaced.push(m);
    }
  });
  var selects = {};
  // the labels of the buttons are HTML (escaped by plotly-groups.js): the
  // text of an inert document
  var parser = new DOMParser();
  var text = function(label) {
    return parser.parseFromString(String(label), "text/html").body.textContent;
  };
  var fill = function(m) {
    var menu = el.layout.updatemenus[m];
    var select = selects[m];
    var items = asArray(menu.buttons).map(function(button) {
      return text(button.label);
    });
    var current = Array.prototype.map.call(select.options, function(option) {
      return option.textContent;
    });
    if (items.join("\n") !== current.join("\n")) {
      select.textContent = "";
      items.forEach(function(item) {
        var option = document.createElement("option");
        option.textContent = item;
        select.appendChild(option);
      });
    }
    var active = menu.active === undefined ? 0 : menu.active;
    select.selectedIndex = active >= 0 && active < items.length ? active : -1;
  };
  var choose = function(m, k) {
    var button = asArray(el.layout.updatemenus[m].buttons)[k];
    var method = button.method || "restyle";
    var done = method !== "skip" && typeof Plotly[method] === "function" ?
      Plotly[method].apply(null, [el].concat(asArray(button.args))) : null;
    Promise.resolve(done).then(function() {
      var update = {};
      update["updatemenus[" + m + "].active"] = k;
      return Plotly.relayout(el, update);
    }).then(function() {
      el.emit("plotly_buttonclicked", {
        menu: el._fullLayout.updatemenus[m], button: button, active: k
      });
    });
  };
  if (replaced.length > 0) {
    var bar = document.createElement("div");
    bar.className = "yasomi-menus";
    var hidden = {};
    replaced.forEach(function(m) {
      var name = el.layout.updatemenus[m].name;
      var label = document.createElement("label");
      if (labels[name]) {
        label.appendChild(document.createTextNode(labels[name] + " "));
      }
      var select = document.createElement("select");
      select.addEventListener("change", function() {
        choose(m, select.selectedIndex);
      });
      label.appendChild(select);
      bar.appendChild(label);
      selects[m] = select;
      fill(m);
      hidden["updatemenus[" + m + "].visible"] = false;
      (el.layout.annotations || []).forEach(function(note, a) {
        if (name !== undefined && note.name === name) {
          hidden["annotations[" + a + "].visible"] = false;
        }
      });
    });
    el.parentNode.insertBefore(bar, el);
    Plotly.relayout(el, hidden);
    el.on("plotly_relayout", function() {
      replaced.forEach(fill);
    });
  }
  el.yasomiTouch = {coarse: true, menus: replaced.length > 0 ? bar : null};
}
