// Responsibilities of the observations of a GTM, drawn on a click on the
// posterior means of som_plotly(type = "means").
//
// The figure holds, in layout.meta.responsibilities, the responsibilities
// of each observation larger than a thousandth of its largest one (units,
// from 0, and values), the latent points of the units (centres) and how to
// find those of the nodes of the hidden heatmap of the responsibilities
// (the trace whose meta.gtm_role is "responsibilities"): from their
// coordinates on the map for a flat map (offset, line), stored for a
// sphere (points, in thousandths, continuing the map beyond its outline,
// under the white mask of the figure; a null point is left out). The
// responsibilities are smoothed at the nodes as by latent_smooth() in R:
// Nadaraya-Watson with a Gaussian of standard deviation sd of the
// distances between latent points (chords along the axes that wrap), the
// units beyond cutoff left out. The sums of the weights of all the units,
// shared by the observations, are computed at the first click.
//
// A click on an observation (the traces whose meta.observations give the
// observation of each point) hides the background (meta.gtm_role
// "background") and draws its responsibilities, its posterior mean (the
// trace "mean") and its name in the title;
// a second click on it, or a double click (whose second click plotly.js
// also emits, ignored), draws the background again.
// el.yasomiResponsibilities (show(), clear(), state()) serves the checks.
// This function is called by htmlwidgets::onRender() when the figure is
// drawn.
function(el, x) {
  if (el.yasomiResponsibilities) {
    return;
  }
  var meta = el.layout.meta && el.layout.meta.responsibilities;
  if (!meta) {
    return;
  }
  var asArray = function(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value : [value];
  };
  var role = function(name) {
    for (var i = 0; i < el.data.length; i++) {
      var trace = el.data[i];
      if (trace.meta && trace.meta.gtm_role === name) {
        return i;
      }
    }
    return -1;
  };
  var heatmap = role("responsibilities");
  var dot = role("mean");
  var background = role("background");
  var prompt = el.layout.title && el.layout.title.text || "";
  var dimension = meta.dimension;
  var centres = asArray(meta.centres);
  var periods = asArray(meta.periods);
  var units = centres.length / dimension;
  var spread = 2 * meta.sd * meta.sd;
  var cutoff = meta.cutoff * meta.cutoff;
  var columns = 0;
  var rows = 0;
  var nodes = null;
  var totals = null;
  var chord = function(difference, period) {
    if (!(period > 0)) {
      return difference;
    }
    return period / Math.PI * Math.abs(Math.sin(Math.PI * difference / period));
  };
  // the squared distance between a node and a unit, Infinity beyond the
  // cutoff
  var squared = function(node, unit) {
    var sum = 0;
    for (var axis = 0; axis < dimension; axis++) {
      var difference = chord(
        nodes[dimension * node + axis] - centres[dimension * unit + axis],
        periods[axis]
      );
      sum += difference * difference;
      if (sum > cutoff) {
        return Infinity;
      }
    }
    return sum;
  };
  var setup = function() {
    var trace = el.data[heatmap];
    var xs = asArray(trace.x);
    var ys = asArray(trace.y);
    columns = xs.length;
    rows = ys.length;
    var count = columns * rows;
    nodes = new Float64Array(dimension * count);
    if (dimension === 3) {
      var points = asArray(meta.points);
      for (var i = 0; i < dimension * count; i++) {
        nodes[i] = points[i] === null ? NaN : points[i] * meta.scale;
      }
    } else {
      var offset = asArray(meta.offset);
      var line = typeof meta.line === "number" ? meta.line : null;
      for (var row = 0; row < rows; row++) {
        for (var column = 0; column < columns; column++) {
          var node = row * columns + column;
          nodes[2 * node] = xs[column] - offset[0];
          nodes[2 * node + 1] = line === null ? ys[row] - offset[1] : line;
        }
      }
    }
    totals = new Float64Array(count);
    for (var k = 0; k < count; k++) {
      if (isNaN(nodes[dimension * k])) {
        continue;
      }
      for (var unit = 0; unit < units; unit++) {
        var distance = squared(k, unit);
        if (distance < Infinity) {
          totals[k] += Math.exp(-distance / spread);
        }
      }
    }
  };
  // the smoothed responsibilities of an observation, row by row
  var smooth = function(observation) {
    if (nodes === null) {
      setup();
    }
    var kept = asArray(meta.units[observation]);
    var values = asArray(meta.values[observation]);
    var z = [];
    var top = 0;
    for (var row = 0; row < rows; row++) {
      var line = new Array(columns);
      for (var column = 0; column < columns; column++) {
        var node = row * columns + column;
        if (isNaN(nodes[dimension * node])) {
          line[column] = null;
          continue;
        }
        var sum = 0;
        for (var m = 0; m < kept.length; m++) {
          var distance = squared(node, kept[m]);
          if (distance < Infinity) {
            sum += Math.exp(-distance / spread) * values[m];
          }
        }
        var value = totals[node] > 0 ? sum / totals[node] : 0;
        line[column] = value;
        if (value > top) {
          top = value;
        }
      }
      z.push(line);
    }
    return {z: z, top: top};
  };
  var current = null;
  var label = function(text) {
    return Plotly.relayout(el, {"title.text": text});
  };
  var show = function(observation, x, y) {
    var smoothed = smooth(observation);
    current = observation;
    var done = [
      Plotly.restyle(el, {
        z: [smoothed.z], zmax: smoothed.top > 0 ? smoothed.top : 1,
        visible: true
      }, [heatmap]),
      Plotly.restyle(el, {x: [[x]], y: [[y]], visible: true}, [dot])
    ];
    if (background >= 0) {
      done.push(Plotly.restyle(el, {visible: false}, [background]));
    }
    var names = asArray(meta.names);
    done.push(label("Responsibilities of <b>" + names[observation] + "</b>"));
    return Promise.all(done);
  };
  var clear = function() {
    if (current === null) {
      return Promise.resolve();
    }
    current = null;
    var done = [Plotly.restyle(el, {visible: false}, [heatmap, dot])];
    if (background >= 0) {
      done.push(Plotly.restyle(el, {visible: true}, [background]));
    }
    done.push(label(prompt));
    return Promise.all(done);
  };
  // the observation of a point, or null
  var observationOf = function(point) {
    var trace = el.data[point.curveNumber];
    var observations = asArray(trace && trace.meta &&
      trace.meta.observations);
    if (observations.length === 0) {
      return null;
    }
    var observation = observations.length === 1 ? observations[0] :
      observations[point.pointNumber];
    return observation === undefined ? null : Number(observation);
  };
  // plotly.js emits plotly_click for the second click of a double click
  // too, right after plotly_doubleclick: that click is ignored
  var doubled = false;
  el.on("plotly_click", function(data) {
    var point = data && data.points && data.points[0];
    if (!point || doubled) {
      return;
    }
    var observation = observationOf(point);
    if (observation === null) {
      return;
    }
    // after the other handlers of the click: the tooltip of a tap (see
    // plotly-touch.js) is placed before the colour bar of the
    // responsibilities changes the layout for a moment
    setTimeout(function() {
      if (observation === current) {
        clear();
      } else {
        show(observation, point.x, point.y);
      }
    }, 0);
  });
  el.on("plotly_doubleclick", function() {
    doubled = true;
    setTimeout(function() {
      doubled = false;
    }, 0);
    clear();
  });
  el.yasomiResponsibilities = {
    // the observation from 0, drawn at its posterior mean
    show: function(observation) {
      for (var i = 0; i < el.data.length; i++) {
        var trace = el.data[i];
        var observations = asArray(trace.meta && trace.meta.observations);
        var at = observations.indexOf(observation);
        if (at >= 0) {
          return show(observation, asArray(trace.x)[at], asArray(trace.y)[at]);
        }
      }
      return Promise.resolve();
    },
    clear: clear,
    state: function() {
      var trace = el.data[heatmap];
      return {
        observation: current, visible: trace.visible === true,
        z: trace.z, x: asArray(trace.x), y: asArray(trace.y)
      };
    }
  };
}
