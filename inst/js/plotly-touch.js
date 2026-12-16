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
// select mode of plotly.js. Two fingers zoom and move them, which plotly.js
// does not: the ranges of the plot under the fingers are relaid out, one
// relayout at a time, so that the point between the fingers stays between
// them, the scale of both axes changing as the distance between the
// fingers (a map keeps its aspect ratio); plotly.js does not see the second
// finger, and ends the gesture of the first one without a click
// (el._dragging is false). Their dropdown menus are
// replaced by select elements above the figure (the picker of the system):
// choosing an item runs its button, sets the active item of the hidden menu
// and emits plotly_buttonclicked, as plotly.js does, for the scripts that
// handle the menus (plotly-groups.js, plotly-highlight.js); the select
// elements follow the changes of the menus (their items, the active one).
// The annotation named after a menu, its title, is hidden with it, and a
// slider beside the menu of the groups takes the whole width.
//
// On such a device, a narrow figure (a phone held upright: less than 500
// pixels) has a compact layout, restored when it widens: the legend and the
// colour bars are horizontal, at the bottom of the figure (placed in pixels
// of the container, from the heights measured once drawn: the legend at the
// bottom, the colour bars above it, then the x axis or the slider below the
// plot), the maps (no axes, or a scene) lose their left margin, and the
// panel of the editor of the groups moves below the figure.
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

  // two fingers zoom and move a figure in two dimensions, which plotly.js
  // does not: the point of the plot between the fingers stays between them,
  // and both axes change their scale by the ratio of the distances between
  // the fingers (a map keeps its aspect ratio)
  var pinchZoom = function() {
    var pinch = null;
    // the latest ranges of the gesture, drawn one relayout at a time
    var waiting = null;
    var drawing = false;
    var draw = function() {
      if (drawing || waiting === null) {
        return;
      }
      var update = waiting;
      waiting = null;
      drawing = true;
      Promise.resolve(Plotly.relayout(el, update)).then(function() {
        drawing = false;
        draw();
      }, function() {
        drawing = false;
      });
    };
    var fingers = function(touches) {
      var a = touches[0];
      var b = touches[1];
      return {
        x: (a.clientX + b.clientX) / 2,
        y: (a.clientY + b.clientY) / 2,
        distance: Math.hypot(a.clientX - b.clientX, a.clientY - b.clientY)
      };
    };
    // the axes of the plot under a point of the viewport, with its range in
    // linear coordinates and its pixels in the viewport
    var axisAt = function(axis, origin) {
      return {
        name: axis._name, fixed: axis.fixedrange === true,
        low: axis.r2l(axis.range[0]), high: axis.r2l(axis.range[1]),
        start: origin + axis._offset, length: axis._length, axis: axis
      };
    };
    var plotAt = function(x, y) {
      var paper = el.querySelector(".main-svg");
      var plots = el._fullLayout._plots || {};
      if (!paper) {
        return null;
      }
      var box = paper.getBoundingClientRect();
      var found = null;
      Object.keys(plots).forEach(function(id) {
        var xaxis = plots[id].xaxis;
        var yaxis = plots[id].yaxis;
        if (found || !xaxis || !yaxis) {
          return;
        }
        var horizontal = axisAt(xaxis, box.left);
        var vertical = axisAt(yaxis, box.top);
        var inside = x >= horizontal.start &&
          x <= horizontal.start + horizontal.length &&
          y >= vertical.start && y <= vertical.start + vertical.length;
        if (inside && !(horizontal.fixed && vertical.fixed)) {
          found = {x: horizontal, y: vertical};
        }
      });
      return found;
    };
    // the range of an axis that puts the value at the pixel from of the
    // start of the gesture at the pixel to, with a span scaled by ratio
    // (the vertical pixels go downwards)
    var moved = function(state, from, to, ratio, vertical) {
      var span = state.high - state.low;
      var position = function(pixel) {
        var fraction = (pixel - state.start) / state.length;
        return vertical ? 1 - fraction : fraction;
      };
      var value = state.low + position(from) * span;
      var low = value - position(to) * span * ratio;
      return [state.axis.l2r(low), state.axis.l2r(low + span * ratio)];
    };
    el.addEventListener("touchstart", function(event) {
      if (event.touches.length !== 2 || !event.cancelable) {
        return;
      }
      var start = fingers(event.touches);
      var axes = plotAt(start.x, start.y);
      if (axes === null || start.distance < 1) {
        return;
      }
      // neither the browser (its zoom of the page) nor plotly.js sees the
      // second finger, and plotly.js ends the gesture of the first one
      // without a click (as a drag)
      event.preventDefault();
      event.stopPropagation();
      el._dragging = false;
      hide();
      pinch = {start: start, axes: axes};
    }, {capture: true, passive: false});
    el.addEventListener("touchmove", function(event) {
      if (pinch === null) {
        return;
      }
      if (event.cancelable) {
        event.preventDefault();
      }
      event.stopPropagation();
      // a finger lifted: the figure stays as it is
      if (event.touches.length !== 2) {
        return;
      }
      var now = fingers(event.touches);
      var ratio = pinch.start.distance / Math.max(now.distance, 1);
      ratio = Math.min(Math.max(ratio, 0.02), 50);
      var update = {};
      var x = pinch.axes.x;
      var y = pinch.axes.y;
      if (!x.fixed) {
        update[x.name + ".range"] = moved(x, pinch.start.x, now.x, ratio,
          false);
      }
      if (!y.fixed) {
        update[y.name + ".range"] = moved(y, pinch.start.y, now.y, ratio,
          true);
      }
      waiting = update;
      draw();
    }, {capture: true, passive: false});
    var end = function(event) {
      if (pinch === null) {
        return;
      }
      // no mouse events of the browser after the gesture
      if (event.cancelable) {
        event.preventDefault();
      }
      if (event.touches.length === 0) {
        pinch = null;
      }
    };
    el.addEventListener("touchend", end, {capture: true, passive: false});
    el.addEventListener("touchcancel", end, {capture: true, passive: false});
  };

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
    pinchZoom();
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
      if (name === "yasomi-groups") {
        (el.layout.sliders || []).forEach(function(slider, s) {
          hidden["sliders[" + s + "].x"] = 0;
          hidden["sliders[" + s + "].len"] = 1;
        });
      }
    });
    el.parentNode.insertBefore(bar, el);
    Plotly.relayout(el, hidden);
    el.on("plotly_relayout", function() {
      replaced.forEach(fill);
    });
  }

  // the compact layout of narrow figures
  var narrow = 500;
  var gap = 6;
  var get = function(object, path) {
    return path.split(".").reduce(function(value, name) {
      return value === null || value === undefined ? undefined : value[name];
    }, object);
  };
  // the values given before the compact layout, to restore them (null:
  // the default of plotly.js)
  var saved = {layout: {}, traces: {}};
  var save = function(store, object, update) {
    Object.keys(update).forEach(function(path) {
      if (!(path in store)) {
        var value = get(object, path);
        store[path] = value === undefined ? null : value;
      }
    });
  };
  // the changes of the values given (the others are already set; null
  // restores a default, which plotly.js removes from the layout)
  var changes = function(object, update) {
    var changed = {};
    Object.keys(update).forEach(function(path) {
      var value = get(object, path);
      var wanted = update[path];
      if ((value === undefined ? null : value) !==
        (wanted === undefined ? null : wanted)) {
        changed[path] = wanted;
      }
    });
    return changed;
  };
  var empty = function(update) {
    return Object.keys(update).length === 0;
  };
  // the visible colour bars, with the prefix of their attributes
  var colourBars = function() {
    var found = [];
    el._fullData.forEach(function(trace) {
      if (trace.visible !== true) {
        return;
      }
      if (trace.showscale === true && trace.colorbar) {
        found.push({
          index: trace.index, uid: trace.uid, full: trace, prefix: "colorbar."
        });
      } else if (trace.marker && trace.marker.showscale === true &&
        trace.marker.colorbar) {
        found.push({
          index: trace.index, uid: trace.uid, full: trace,
          prefix: "marker.colorbar."
        });
      }
    });
    return found;
  };
  // the drawings of the colour bars of a trace: their class is cb and the
  // uid of the trace (cb<uid>-marker for the markers of some traces)
  var barNodes = function(uid) {
    var name = "cb" + uid;
    return Array.prototype.filter.call(el.querySelectorAll("g.colorbar"),
      function(node) {
        return Array.prototype.some.call(node.classList, function(item) {
          return item === name || item.indexOf(name + "-") === 0;
        });
      });
  };
  var isMap = function(layout) {
    var hidden = function(axis) {
      return !axis || axis.visible === false;
    };
    return !!layout.scene || hidden(layout.xaxis) && hidden(layout.yaxis);
  };
  // the changes of the layout and of the traces towards the compact layout
  // (or back): null when there is none
  var target = function() {
    var layout = el._fullLayout;
    var wide = layout.width >= narrow;
    var update = {layout: {}, traces: [], dock: !wide};
    if (wide) {
      update.layout = changes(el.layout, saved.layout);
      Object.keys(saved.traces).forEach(function(index) {
        var changed = changes(el.data[index], saved.traces[index]);
        if (!empty(changed)) {
          update.traces.push({index: Number(index), update: changed});
        }
      });
      return update;
    }
    var height = layout.height;
    var bars = colourBars();
    var legend = layout.showlegend ? el.querySelector("g.legend") : null;
    var turned = {};
    var pending = false;
    if (legend) {
      turned = {
        "legend.orientation": "h", "legend.xref": "container", "legend.x": 0,
        "legend.xanchor": "left", "legend.yref": "container",
        "legend.yanchor": "bottom", "legend.title.side": "top",
        // the traces of the selections of plotly::highlight() have a legend
        // group, after which a horizontal legend puts an item per line
        "legend.traceorder": "normal"
      };
      pending = layout.legend.orientation !== "h";
    }
    bars.forEach(function(bar) {
      var trace = {};
      var options = {
        orientation: "h", xref: "paper", x: 0.5, xanchor: "center",
        lenmode: "fraction", len: 0.9, thickness: 12, "title.side": "top",
        yref: "paper", yanchor: "bottom", ypad: 4
      };
      Object.keys(options).forEach(function(name) {
        trace[bar.prefix + name] = options[name];
      });
      bar.update = trace;
      pending = pending || get(bar.full, bar.prefix + "orientation") !== "h";
    });
    // the heights, once the legend and the colour bars are horizontal
    var box = el.getBoundingClientRect();
    var plotBottom = box.top + layout._size.t + layout._size.h;
    var below = function(selector) {
      return Array.prototype.reduce.call(el.querySelectorAll(selector),
        function(extent, node) {
          var rect = node.getBoundingClientRect();
          return rect.height > 0 ?
            Math.max(extent, Math.ceil(rect.bottom - plotBottom)) : extent;
        }, 0);
    };
    // first at the bottom, until they are measured
    var bottom = 4;
    if (legend) {
      turned["legend.y"] = bottom / height;
      if (!pending) {
        bottom += Math.ceil(legend.getBoundingClientRect().height) + gap;
      }
    }
    var stack = bars.slice().reverse().map(function(bar) {
      var node = barNodes(bar.uid)[0];
      var position = bottom;
      if (!pending && node) {
        bottom += Math.ceil(node.getBoundingClientRect().height) + gap;
      }
      return {bar: bar, position: position};
    });
    var above = layout.scene ? 0 :
      Math.max(below(".slider-container"), below(".xaxislayer-above"),
        below(".g-xtitle"));
    var margins = {};
    var marginBottom = pending ? layout.margin.b : bottom + above;
    if (!pending) {
      margins["margin.b"] = marginBottom;
    }
    // the colour bars in the coordinates of the plot: plotly.js 2 draws the
    // title of a horizontal bar placed in those of the container over the
    // bar
    var plotHeight = height - layout._size.t - marginBottom;
    stack.forEach(function(item) {
      var y = (item.position - marginBottom) / plotHeight;
      item.bar.update[item.bar.prefix + "y"] = Math.round(y * 1e4) / 1e4;
    });
    if (isMap(layout)) {
      margins["margin.l"] = 8;
      margins["margin.r"] = 8;
    }
    Object.assign(turned, margins);
    save(saved.layout, el.layout, turned);
    update.layout = changes(el.layout, turned);
    bars.forEach(function(bar) {
      saved.traces[bar.index] = saved.traces[bar.index] || {};
      save(saved.traces[bar.index], el.data[bar.index], bar.update);
      var changed = changes(el.data[bar.index], bar.update);
      if (!empty(changed)) {
        update.traces.push({index: bar.index, update: changed});
      }
    });
    return update;
  };
  // the ranges of the axes given: plotly.js writes the ranges it widens to
  // keep the scale of the maps into the layout, which a narrower plot then
  // widens again (the maps shrink at each change of the plot): those of the
  // data of the widget in the page are given again
  var given;
  var givenRanges = function(update) {
    if (given === undefined) {
      given = null;
      var script = document.querySelector(
        "script[data-for=\"" + el.id + "\"]");
      try {
        given = JSON.parse(script.textContent).x.layout;
      } catch (error) {
        given = null;
      }
    }
    ["xaxis", "yaxis"].forEach(function(axis) {
      var range = given && given[axis] && given[axis].range;
      if (Array.isArray(range)) {
        update[axis + ".range"] = range.slice();
      }
    });
  };
  var lastWidth = el._fullLayout.width;
  var busy = false;
  var rounds = 0;
  // the times of the last updates: a figure that never settles stops
  var times = [];
  var compact = function(again) {
    if (busy) {
      return;
    }
    rounds = again ? rounds + 1 : 0;
    var now = Date.now();
    times = times.filter(function(time) {
      return now - time < 2000;
    });
    if (times.length >= 10) {
      return;
    }
    var update = target();
    if (el.yasomiEditor && el.yasomiEditor.dock) {
      el.yasomiEditor.dock(update.dock);
    }
    var resized = Object.keys(update.layout).some(function(path) {
      return path.indexOf("margin.") === 0;
    }) || el._fullLayout.width !== lastWidth;
    lastWidth = el._fullLayout.width;
    if (resized && !el._fullLayout.scene) {
      givenRanges(update.layout);
    }
    if (rounds > 4 || empty(update.layout) && update.traces.length === 0) {
      return;
    }
    busy = true;
    times.push(now);
    var done = Promise.resolve(empty(update.layout) ? null :
      Plotly.relayout(el, update.layout));
    update.traces.forEach(function(trace) {
      done = done.then(function() {
        // plotly.js 2 keeps the ticks of a colour bar turned by a restyle
        // (the old and the new ones, then a figure too high): the bar is
        // drawn again
        var turn = Object.keys(trace.update).some(function(path) {
          return /colorbar\.orientation$/.test(path);
        });
        var full = el._fullData.find(function(data) {
          return data.index === trace.index;
        });
        if (turn && full) {
          barNodes(full.uid).forEach(function(node) {
            node.parentNode.removeChild(node);
          });
        }
        return Plotly.restyle(el, trace.update, [trace.index]);
      });
    });
    done.then(function() {
      busy = false;
      compact(true);
    }, function() {
      busy = false;
    });
  };
  el.on("plotly_afterplot", function() {
    compact(false);
  });
  compact(false);
  el.yasomiTouch = {coarse: true, menus: replaced.length > 0 ? bar : null};
}
