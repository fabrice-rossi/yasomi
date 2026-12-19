// Editor of the groups of the units of the figures of som_plotly(edit_groups
// = TRUE). Three traces of the figure, marked by meta.editor, draw the
// groups: "borders", the borders between the groups, with every side between
// neighbouring units in its meta (units from and to, from 1, and the ends of
// the side); "groups", a marker of the colour of its group at each unit; and
// "units", rings shown around the units selected, whose meta holds the groups
// the editor starts from: the group of each unit in labels (null for none),
// their names in groups, their colours in colours, the colours of new groups
// in palette, and insert, whether the tooltips give the groups.
//
// A panel on the left of the map lists the groups, each with a box to check
// it, its colour and its name, which can be changed, and its number of units.
// Its buttons make a new group of the units selected (by a box or a lasso,
// or by taps with a finger: the event yasomi_unit_tap of plotly-touch.js),
// add them to the group checked, remove them from their groups, merge the
// groups checked into the first one, delete the groups checked, and go back
// to the groups the editor started from, or to the partition of the slider
// of the super-clusters, which also resets the groups when it moves. The
// groups are exported as R code, a vector of the group of each unit (NA for
// none) copied to the clipboard, or as a CSV file. Each change redraws the
// borders and the markers, and calls the script of the groups
// (plotly-groups.js), which writes the groups in the tooltips and in the menu
// of the groups. el.yasomiEditor gives the state of the editor and its
// actions, for checks, and dock(), which moves the panel below the figure.
// The panel, the state and the actions are those of editor-core.js, shared
// with the editor of som_girafe() and inlined by R at the line "// @include
// editor-core.js". This function is called by htmlwidgets::onRender() when
// the figure is drawn.
function(el, x) {
  if (el.yasomiEditor) {
    return;
  }
  var traces = {};
  x.data.forEach(function(trace, i) {
    if (trace.meta && trace.meta.editor) {
      traces[trace.meta.editor] = i;
    }
  });
  if (traces.units === undefined) {
    return;
  }
  var setup = x.data[traces.units].meta;
  var sides = x.data[traces.borders].meta;
  // the hint of the messages of the editor
  var selectHint = "Select units first, with the box or the lasso.";
  // @include editor-core.js

  // the panel
  if (window.getComputedStyle(el).position === "static") {
    el.style.position = "relative";
  }
  el.appendChild(panel);
  // the panel lies over the left margin of the figure or, docked, below
  // the figure (on narrow touch screens, by plotly-touch.js)
  var docked = false;
  var fit = function() {
    panel.style.maxHeight = docked ? "none" :
      Math.max(el.clientHeight - 8, 100) + "px";
  };
  var dock = function(below) {
    if (below === docked) {
      return;
    }
    docked = below;
    panel.style.position = below ? "static" : "absolute";
    panel.style.width = below ? "auto" : "190px";
    if (below) {
      el.parentNode.insertBefore(panel, el.nextSibling);
    } else {
      el.appendChild(panel);
    }
    fit();
  };
  fit();
  el.on("plotly_relayout", fit);

  // the units selected, from the rings of the units
  var selection = function() {
    var points = el.data[traces.units].selectedpoints;
    return asArray(points).map(Number).sort(function(a, b) {
      return a - b;
    });
  };
  var showSelection = function() {
    var units = selection().length;
    selected.textContent = units === 0 ? "No unit selected" :
      units + (units === 1 ? " unit selected" : " units selected");
  };
  el.on("plotly_selected", showSelection);
  // plotly.js unselects the units before a deselection, except after a
  // double tap (plotly-touch.js), which unselects the units tapped
  el.on("plotly_deselect", function() {
    if (selection().length === 0) {
      showSelection();
      return;
    }
    setTimeout(function() {
      Plotly.restyle(el, {selectedpoints: [null]}, [traces.units])
        .then(showSelection);
    }, 0);
  });
  // a tap on a unit with a finger (plotly-touch.js) selects it, or
  // unselects it. The tap then selects the observations of the unit: when
  // plotly::highlight() starts to dim the other ones, it unselects the
  // points of every trace, hence the selection set afterwards
  el.on("yasomi_unit_tap", function(event) {
    var units = selection();
    var index = event.unit - 1;
    var at = units.indexOf(index);
    if (at >= 0) {
      units.splice(at, 1);
    } else {
      units.push(index);
    }
    setTimeout(function() {
      Plotly.restyle(el, {
        selectedpoints: [units.length > 0 ? units : null]
      }, [traces.units]).then(showSelection);
    }, 0);
  });

  // the drawing of the groups
  var draw = function() {
    var labels = state.labels;
    var xs = [];
    var ys = [];
    for (var j = 0; j < sides.from.length; j++) {
      var a = labels[sides.from[j] - 1];
      var b = labels[sides.to[j] - 1];
      var shown = a === null || b === null ? (a === null) !== (b === null) :
        a !== b;
      if (shown) {
        xs.push(sides.x[j], sides.xend[j], null);
        ys.push(sides.y[j], sides.yend[j], null);
      }
    }
    var none = "rgba(0, 0, 0, 0)";
    var colours = labels.map(function(label) {
      return label === null ? none : state.colours[label];
    });
    var lines = labels.map(function(label) {
      return label === null ? none : "#ffffff";
    });
    var done = [
      // drawn from the layout of the figure, then moved with a rotated map
      Plotly.restyle(el, {x: [xs], y: [ys]}, [traces.borders]).then(
        function() {
          if (el.yasomiRotation) {
            el.yasomiRotation.rebase(traces.borders);
          }
        }
      ),
      Plotly.restyle(el, {
        "marker.color": [colours], "marker.line.color": [lines]
      }, [traces.groups])
    ];
    if (el.yasomiGroups) {
      done.push(el.yasomiGroups.set(labels, state.groups, insert));
    }
    showList();
    return Promise.all(done);
  };

  // the slider of the super-clusters starts the groups again from its
  // partition
  el.on("plotly_sliderchange", function(event) {
    if (!event.slider || event.slider.name !== "yasomi-partitions") {
      return;
    }
    base = event.step.args[0];
    editor.reset();
  });

  state = copyState(base);
  editor.dock = dock;
  el.yasomiEditor = editor;
  showSelection();
  showList();
}
