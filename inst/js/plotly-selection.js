// Description of the selected observations, the "selection" display of
// som_plotly(). The trace of bars carries in meta.selection the group of
// crosstalk of the observations, their keys and weights, and the variables
// that describe them: numerical ones (values) and categorical ones (levels,
// and the codes of the levels of the observations, from 1), missing values
// being null. When the selection of the group changes, in any view, the
// figure draws the test values of the variables in the selected
// observations, as describe_units() computes them (Lebart et al.): the
// difference between the mean of the selection and the overall mean,
// divided by its standard deviation under random drawing without
// replacement; each level of a categorical variable is described by its
// indicator. The weights of the observations act as replication counts, and
// the missing values are ignored, variable by variable. el.yasomiSelection
// describes any keys, for checks. This function is called by
// htmlwidgets::onRender() when the figure is drawn.
function(el, x) {
  if (el.yasomiSelection) {
    return;
  }
  var setup = x.data[0].meta.selection;
  var asArray = function(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value : [value];
  };
  var keys = asArray(setup.keys);
  var weights = asArray(setup.weights);
  var rows = {};
  keys.forEach(function(key, i) {
    (rows[String(key)] = rows[String(key)] || []).push(i);
  });
  // one column per numerical variable and per level, with its overall mean
  // and variance
  var columns = [];
  asArray(setup.columns).forEach(function(column) {
    if (column.levels === undefined) {
      columns.push({
        label: column.variable, level: false, values: asArray(column.values)
      });
      return;
    }
    var codes = asArray(column.codes);
    asArray(column.levels).forEach(function(level, l) {
      columns.push({
        label: column.variable + "=" + level, level: true,
        values: codes.map(function(code) {
          return code === null ? null : (code === l + 1 ? 1 : 0);
        })
      });
    });
  });
  columns.forEach(function(column) {
    var n = 0;
    var sum = 0;
    column.values.forEach(function(value, i) {
      if (value !== null) {
        n += weights[i];
        sum += weights[i] * value;
      }
    });
    var overall = sum / n;
    var squares = 0;
    column.values.forEach(function(value, i) {
      if (value !== null) {
        squares += weights[i] * (value - overall) * (value - overall);
      }
    });
    column.n = n;
    column.overall = overall;
    column.variance = squares / n;
  });
  var number = function(value) {
    return String(Number(value.toPrecision(3)));
  };
  var escape = function(text) {
    return String(text).replace(/&/g, "&amp;").replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  };
  // the test values of the observations of the keys, sorted
  var describe = function(selected) {
    var chosen = {};
    asArray(selected).forEach(function(key) {
      (rows[String(key)] || []).forEach(function(i) { chosen[i] = true; });
    });
    var indices = Object.keys(chosen).map(Number);
    var described = [];
    columns.forEach(function(column) {
      var size = 0;
      var sum = 0;
      indices.forEach(function(i) {
        var value = column.values[i];
        if (value !== null) {
          size += weights[i];
          sum += weights[i] * value;
        }
      });
      if (size === 0) {
        return;
      }
      var mean = sum / size;
      var deviation = Math.sqrt(column.variance / size *
        (column.n - size) / Math.max(column.n - 1, 1));
      described.push({
        label: column.label, level: column.level, size: size, mean: mean,
        overall: column.overall,
        test_value: deviation > 0 ? (mean - column.overall) / deviation : 0
      });
    });
    described.sort(function(a, b) { return b.test_value - a.test_value; });
    return {observations: indices.length, rows: described};
  };
  var colour = function(value) {
    if (value >= 0) {
      return value >= 2 ? "#B2182B" : "#F4A582";
    }
    return value <= -2 ? "#2166AC" : "#92C5DE";
  };
  var draw = function(selected) {
    var description = describe(selected);
    var described = description.rows;
    var labels = described.map(function(row) { return row.label; });
    var texts = described.map(function(row) {
      var what = row.level ? "proportion" : "mean";
      return "<b>" + escape(row.label) + "</b><br>" + what +
        " in the selection: " + number(row.mean) + " (overall " +
        number(row.overall) + ")<br>test value: " + number(row.test_value);
    });
    var text = description.observations === 0 ?
      "Select observations in a linked view" :
      description.observations + " of " + keys.length +
        " observations selected";
    // the labels of the axis, cut when they are long
    var ticks = labels.map(function(label) {
      return escape(label.length > 30 ? label.slice(0, 29) + "\u2026" : label);
    });
    return Promise.all([
      Plotly.restyle(el, {
        x: [described.map(function(row) { return row.test_value; })],
        y: [labels], hovertext: [texts],
        "marker.color": [described.map(function(row) {
          return colour(row.test_value);
        })]
      }, [0]),
      Plotly.relayout(el, {
        "title.text": text, "yaxis.categoryorder": "array",
        "yaxis.categoryarray": labels, "yaxis.tickvals": labels,
        "yaxis.ticktext": ticks
      })
    ]);
  };
  var selection = new crosstalk.SelectionHandle(setup.group);
  selection.on("change", function(event) {
    draw(event.value);
  });
  el.yasomiSelection = {describe: describe, draw: draw};
  if (selection.value && selection.value.length > 0) {
    draw(selection.value);
  }
}
