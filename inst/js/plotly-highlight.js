// Highlight of a variable across the glyphs of the "prototypes" and "data"
// displays of som_plotly(). The menu named "yasomi-variables" chooses the
// variable, its first button none; each other button carries in args[0]
// the index of its variable (from 1), the HTML line of its value in the
// tooltip of each unit (lines, when the tooltips give values) and, for the
// lines and the stars, the coordinates of its vertices (x and y, objects
// whose keys are the glyphs: the buttons of plotly-glyphs.js switch the
// glyph shown, el.yasomiGlyphs giving it). Hovering
// a button of the open menu, or an item of the legend of the bars, shows
// its variable until the pointer leaves; a click on an item of the legend
// chooses its variable, a second click none.
//
// The traces changed are marked by meta.highlight_role: "glyphs", the
// lines and the stars, drawn in meta.colours[1] when a variable is shown;
// "bars", the bars of the variable meta.variable, dimmed when another one
// is shown; "vertices", the marks of the vertices, segments ending with
// dots of meta.size when meta.segments; "tips", the tooltips of the units,
// whose meta.highlight tells the script of the tooltips the variable to
// highlight on their glyphs.
//
// This function is called by htmlwidgets::onRender() when the figure is
// drawn; el.yasomiHighlight serves the script of the glyphs (refresh(),
// when the glyph changes) and the checks of the page.
function(el, x) {
  if (el.yasomiHighlight) {
    return;
  }
  var menuName = "yasomi-variables";
  // the opacity of the bars of the other variables
  var dimmed = 0.25;
  // the variables chosen and shown (chosen or hovered), from 0, -1 for
  // none
  var chosen = -1;
  var shown = -1;
  // the lines written in the tooltips
  var written = [];

  // jsonlite writes a vector of length one as a scalar
  function asArray(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value : [value];
  }

  function menuIndex() {
    var menus = el.layout.updatemenus || [];
    for (var m = 0; m < menus.length; m++) {
      if (menus[m].name === menuName) {
        return m;
      }
    }
    return -1;
  }

  function argsOf(variable) {
    var m = menuIndex();
    if (variable < 0 || m < 0) {
      return null;
    }
    var button = el.layout.updatemenus[m].buttons[variable + 1];
    return button && button.args ? button.args[0] || null : null;
  }

  // the coordinates of the vertices of the glyph shown, from an object
  // whose keys are the glyphs (the only glyph without buttons; none for
  // the bars)
  function ofGlyph(values) {
    if (!values) {
      return [];
    }
    var glyph = el.yasomiGlyphs ? el.yasomiGlyphs.current() : null;
    if (glyph === null) {
      var keys = Object.keys(values);
      return keys.length ? asArray(values[keys[0]]) : [];
    }
    return asArray(values[glyph]);
  }

  // the line of the variable goes below the line of the number of
  // observations (and of the group), which the script of the groups
  // rewrites
  var title = /^<b>Unit \d+<\/b><br>/;
  function withLine(text, old, line) {
    var unit = typeof text === "string" ? title.exec(text) : null;
    if (unit === null) {
      return text;
    }
    var start = unit[0].length;
    if (old) {
      var at = text.indexOf("<br>" + old, start);
      if (at >= 0) {
        text = text.slice(0, at) + text.slice(at + 4 + old.length);
      }
    }
    if (line) {
      var end = text.indexOf("<br>", start);
      if (end < 0) {
        end = text.length;
      }
      text = text.slice(0, end) + "<br>" + line + text.slice(end);
    }
    return text;
  }

  // the changes of a marked trace when `variable` is shown (`args` its
  // button, null for none)
  function changes(trace, variable, args) {
    var meta = trace.meta;
    var on = args !== null;
    switch (meta.highlight_role) {
    case "glyphs":
      return {"line.color": asArray(meta.colours)[on ? 1 : 0]};
    case "bars":
      return {opacity: !on || meta.variable === variable + 1 ? 1 : dimmed};
    case "vertices":
      var xs = on ? ofGlyph(args.x) : [];
      var change = {x: xs, y: on ? ofGlyph(args.y) : []};
      if (meta.segments) {
        // a dot at the end of each segment
        change["marker.size"] = xs.map(function(value, k) {
          return k % 3 === 1 ? meta.size : 0;
        });
      }
      return change;
    case "tips":
      var lines = on ? asArray(args.lines) : [];
      var texts = asArray(trace.hovertext).map(function(text, k) {
        return withLine(text, written[k], lines[k]);
      });
      written = lines;
      var tips = Object.assign({}, meta);
      if (on) {
        tips.highlight = variable + 1;
      } else {
        delete tips.highlight;
      }
      return {hovertext: texts, meta: tips};
    }
    return null;
  }

  // one restyle of all the marked traces; an attribute left undefined for
  // a trace is not changed
  function show(variable) {
    if (variable === shown) {
      return;
    }
    shown = variable;
    var args = argsOf(variable);
    var indices = [];
    var all = [];
    el.data.forEach(function(trace, i) {
      var change = trace.meta && trace.meta.highlight_role ?
        changes(trace, variable, args) : null;
      if (change !== null) {
        indices.push(i);
        all.push(change);
      }
    });
    if (indices.length === 0) {
      return;
    }
    var update = {};
    all.forEach(function(change) {
      Object.keys(change).forEach(function(key) {
        update[key] = all.map(function(other) {
          return other[key];
        });
      });
    });
    var vertices = indices.filter(function(i) {
      return el.data[i].meta.highlight_role === "vertices";
    });
    // the vertices are drawn from the layout of the figure, then moved
    // with a rotated map
    Promise.resolve(Plotly.restyle(el, update, indices)).then(function() {
      if (el.yasomiRotation) {
        el.yasomiRotation.rebase(vertices);
      }
    });
  }

  // a variable chosen, also shown by the menu
  function choose(variable) {
    chosen = variable;
    show(variable);
    var m = menuIndex();
    if (m >= 0 && el.layout.updatemenus[m].active !== variable + 1) {
      var update = {};
      update["updatemenus[" + m + "].active"] = variable + 1;
      Plotly.relayout(el, update);
    }
  }

  // the variable of the item of the legend or of the button of the open
  // menu under the pointer, or null
  function hovered(target) {
    if (!target || !target.closest) {
      return null;
    }
    var item = target.closest(".legend .traces");
    if (item) {
      var data = item.__data__;
      var trace = data && data[0] && data[0].trace;
      var meta = trace && trace.meta;
      return meta && meta.highlight_role === "bars" ? meta.variable - 1 : null;
    }
    var button = target.closest(".updatemenu-dropdown-button");
    var group = button && button.closest(".updatemenu-dropdown-button-group");
    if (!group ||
        Number(group.getAttribute("updatemenu-active-index")) !==
          menuIndex()) {
      return null;
    }
    var buttons = group.querySelectorAll(".updatemenu-dropdown-button");
    var index = Array.prototype.indexOf.call(buttons, button);
    return index < 0 ? null : index - 1;
  }

  // the restyles redraw the legend: the item under the pointer is
  // replaced, and the leaving of the old one never reaches el, so the
  // variable chosen comes back when the pointer enters anything else
  el.addEventListener("mouseover", function(event) {
    var found = hovered(event.target);
    show(found === null ? chosen : found);
  });
  el.addEventListener("mouseleave", function() {
    show(chosen);
  });
  el.on("plotly_buttonclicked", function(event) {
    if (!event.menu || event.menu.name !== menuName) {
      return;
    }
    chosen = event.active - 1;
    show(chosen);
  });
  function legendBars(event) {
    var trace = event.data && event.data[event.curveNumber];
    var meta = trace && trace.meta;
    return meta && meta.highlight_role === "bars" ? meta.variable - 1 : null;
  }
  el.on("plotly_legendclick", function(event) {
    var variable = legendBars(event);
    if (variable === null) {
      return true;
    }
    choose(chosen === variable ? -1 : variable);
    return false;
  });
  el.on("plotly_legenddoubleclick", function(event) {
    return legendBars(event) === null;
  });
  // the variable shown again, on the glyph shown
  function refresh() {
    var variable = shown;
    shown = null;
    show(variable);
  }
  el.yasomiHighlight = {
    show: show,
    choose: choose,
    refresh: refresh,
    state: function() {
      return {chosen: chosen, shown: shown};
    }
  };
}
