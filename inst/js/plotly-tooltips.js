// Tooltips of the figures of som_plotly() that draw glyphs: plotly.js
// writes only text in its own tooltips. The points of the traces whose
// meta.tooltip is "glyph" carry the HTML text of their tooltip in
// hovertext (with hoverinfo "none", plotly.js writes none) and, in
// customdata, the series of the glyphs of their unit: the rescaled values
// of its prototype, or of the values that the display draws in it (its
// observations, the counts of the levels of a factor), in thousandths, an
// empty array for a point that is not a unit. meta holds the glyph and its
// width in pixels, the rescaled mean of the series of all the units, the
// direction of the axes of the stars, the names of the variables (when
// they are few), the colours of the bars (those of the variables on the
// map) and the variable to highlight (from 1), drawn in the colour of the
// highlights of R/plotly-highlight.R.
//
// When the glyphs of the prototypes also draw the observations of the
// units, the figure holds them once, in layout.meta.members (for each
// unit, its series, rescaled as the prototypes), and meta.unit_of gives
// the unit of each point: they are drawn lighter, behind the prototype.
//
// The descriptions of describe_units() draw their test values as the glyph
// "tests", with the threshold of the labels in meta.
//
// Each glyph is drawn by a function of `glyphs`, which takes the series
// and meta and returns an SVG element in pixels, with the frame that its
// box must hold at least: another glyph needs only another such function.
// This function is called by htmlwidgets::onRender() when the figure is
// drawn.
function(el, x) {
  if (el.yasomiTooltips) {
    return;
  }
  el.yasomiTooltips = true;
  var svgns = "http://www.w3.org/2000/svg";
  var axisColour = "#D9D9D9";
  var meanColour = "#808080";
  // highlight_colour() of R/plotly-highlight.R
  var accent = "#D55E00";
  // the narrowest box: its text wraps beyond the width of the glyph
  var minWidth = 180;
  var box = document.createElement("div");
  box.className = "yasomi-tooltip";
  box.style.cssText = [
    "position: fixed", "display: none", "pointer-events: none",
    "z-index: 10000", "background: #FFFFFF", "color: #000000",
    "border: 1px solid #444444", "border-radius: 3px", "padding: 4px 8px",
    "font: 13px 'Open Sans', verdana, arial, sans-serif",
    "line-height: 1.35", "text-align: left", "overflow-wrap: break-word"
  ].join("; ");
  el.appendChild(box);
  var pointer = {x: 0, y: 0};

  // jsonlite writes a vector of length one as a scalar
  function asArray(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value : [value];
  }

  // the series of a unit, each an array of values
  function seriesOf(value) {
    var series = asArray(value);
    if (series.length > 0 && !Array.isArray(series[0])) {
      return [series];
    }
    return series;
  }

  function element(name, attributes) {
    var node = document.createElementNS(svgns, name);
    Object.keys(attributes).forEach(function(key) {
      node.setAttribute(key, attributes[key]);
    });
    return node;
  }

  // what every glyph needs: the number of variables, the size, the names
  // (when there is one per variable), the mean, the variable highlighted
  // (from 0, -1 for none), whether the series after the first are the
  // observations of its unit (meta.members), the order in which the series
  // are drawn, their style (a single one, or a prototype in front of its
  // observations, is filled; several series, or the observations, are
  // drawn lighter) and that of their dots on the variable highlighted
  function setting(series, meta) {
    var n = series[0].length;
    var names = asArray(meta.variables);
    var mean = asArray(meta.mean);
    var highlight =
      typeof meta.highlight === "number" ? meta.highlight - 1 : -1;
    var members = meta.members === true && series.length > 1;
    var single = series.length === 1 || members;
    var order = series.map(function(values, k) {
      return k;
    });
    if (members) {
      // the prototype last, in front
      order.push(order.shift());
    }
    var front = {fill: "rgba(0, 0, 0, 0.15)", stroke: "#000000", width: 1.5};
    var light = members ?
      {fill: "none", stroke: "rgba(0, 0, 0, 0.25)", width: 1} :
      {fill: "none", stroke: "rgba(0, 0, 0, 0.45)", width: 1.5};
    return {
      n: n,
      size: Number(meta.size) > 0 ? Number(meta.size) : 120,
      names: names.length === n ? names : [],
      mean: mean.length === n ? mean : [],
      highlight: highlight >= 0 && highlight < n ? highlight : -1,
      members: members,
      order: order,
      style: function(k) {
        return single && k === 0 ? front : light;
      },
      dot: function(k) {
        if (single && k === 0) {
          return {r: 3, fill: accent};
        }
        return members ? {r: 1.5, fill: accent, "fill-opacity": 0.5} :
          {r: 2, fill: accent, "fill-opacity": 0.7};
      },
      // the values are in thousandths
      value: function(v) {
        return (Number(v) || 0) / 1000;
      }
    };
  }

  // a name longer than `longest` characters (16 by default) is shortened;
  // a chosen one is bold, in the colour of the highlights unless
  // `attributes` give another
  function name(svg, text, x, y, attributes, chosen, longest) {
    var label = element("text", Object.assign({
      x: x, y: y, "font-size": 10, fill: chosen ? accent : "#595959",
      "font-weight": chosen ? "bold" : "normal"
    }, attributes));
    var most = longest || 16;
    text = String(text);
    label.textContent =
      text.length > most ? text.slice(0, most - 1) + "\u2026" : text;
    svg.appendChild(label);
  }

  // stars: the axes turn anticlockwise from the right, or clockwise from
  // the top, as the "stars" glyphs of autoplot()
  function stars(series, meta) {
    var s = setting(series, meta);
    var radius = s.size / 2;
    var clock = meta.clock === true;
    var svg = element("svg", {});
    function vertex(i, length) {
      var angle = 2 * Math.PI * i / s.n;
      var dx = clock ? Math.sin(angle) : Math.cos(angle);
      var dy = clock ? Math.cos(angle) : Math.sin(angle);
      return [length * dx, -length * dy];
    }
    function points(v) {
      var all = v.map(function(value, i) {
        var p = vertex(i, radius * s.value(value));
        return p[0].toFixed(1) + "," + p[1].toFixed(1);
      });
      // a single variable: a ray from the centre
      return (all.length === 1 ? ["0.0,0.0"].concat(all) : all).join(" ");
    }
    for (var i = 0; i < s.n; i++) {
      var chosen = i === s.highlight;
      var end = vertex(i, radius);
      svg.appendChild(element("line", {
        x1: 0, y1: 0, x2: end[0], y2: end[1],
        stroke: chosen ? accent : axisColour, "stroke-width": chosen ? 2 : 1
      }));
      if (s.names.length > 0) {
        // the name beyond the end of its axis
        var at = vertex(i, radius + 4);
        var ux = at[0] / (radius + 4);
        var uy = at[1] / (radius + 4);
        name(svg, s.names[i], at[0], at[1], {
          "text-anchor": ux > 0.3 ? "start" : (ux < -0.3 ? "end" : "middle"),
          "dominant-baseline":
            uy > 0.3 ? "hanging" : (uy < -0.3 ? "auto" : "middle")
        }, chosen);
      }
    }
    if (s.mean.length > 0) {
      svg.appendChild(element("polygon", {
        points: points(s.mean), fill: "none", stroke: meanColour,
        "stroke-dasharray": "3,2"
      }));
    }
    s.order.forEach(function(k) {
      var style = s.style(k);
      svg.appendChild(element("polygon", {
        points: points(series[k]), fill: style.fill, stroke: style.stroke,
        "stroke-linejoin": "round"
      }));
    });
    if (s.highlight >= 0) {
      s.order.forEach(function(k) {
        var dot = vertex(
          s.highlight, radius * s.value(series[k][s.highlight])
        );
        svg.appendChild(element("circle", Object.assign({
          cx: dot[0], cy: dot[1]
        }, s.dot(k))));
      });
    }
    svg.frame = [-radius, -radius, radius, radius];
    return svg;
  }

  // the frame of the profiles and the bars: one slot per variable, the
  // names below, turned
  function slots(s, svg, height) {
    var slot = s.size / s.n;
    for (var i = 0; i < s.n && s.names.length > 0; i++) {
      var x = (i + 0.5) * slot;
      name(svg, s.names[i], x, height + 6, {
        "text-anchor": "end", "dominant-baseline": "middle",
        transform: "rotate(-45 " + x + " " + (height + 6) + ")"
      }, i === s.highlight);
    }
    svg.frame = [0, 0, s.size, height];
    return slot;
  }

  // lines: profiles over parallel axes, low values at the bottom
  function lines(series, meta) {
    var s = setting(series, meta);
    var height = Math.round(0.6 * s.size);
    var svg = element("svg", {});
    var slot = slots(s, svg, height);
    function points(v) {
      if (v.length === 1) {
        // a single variable: a dash across its slot
        var y = (height * (1 - s.value(v[0]))).toFixed(1);
        return (0.1 * slot).toFixed(1) + "," + y + " " +
          (0.9 * slot).toFixed(1) + "," + y;
      }
      return v.map(function(value, i) {
        return ((i + 0.5) * slot).toFixed(1) + "," +
          (height * (1 - s.value(value))).toFixed(1);
      }).join(" ");
    }
    for (var i = 0; i < s.n; i++) {
      var chosen = i === s.highlight;
      var x = (i + 0.5) * slot;
      svg.appendChild(element("line", {
        x1: x, y1: 0, x2: x, y2: height,
        stroke: chosen ? accent : axisColour, "stroke-width": chosen ? 2 : 1
      }));
    }
    if (s.mean.length > 0) {
      svg.appendChild(element("polyline", {
        points: points(s.mean), fill: "none", stroke: meanColour,
        "stroke-dasharray": "3,2"
      }));
    }
    s.order.forEach(function(k) {
      var style = s.style(k);
      svg.appendChild(element("polyline", {
        points: points(series[k]), fill: "none", stroke: style.stroke,
        "stroke-width": style.width, "stroke-linejoin": "round"
      }));
    });
    if (s.highlight >= 0) {
      s.order.forEach(function(k) {
        svg.appendChild(element("circle", Object.assign({
          cx: (s.highlight + 0.5) * slot,
          cy: height * (1 - s.value(series[k][s.highlight]))
        }, s.dot(k))));
      });
    }
    return svg;
  }

  // bars: from the bottom, in the colours of the variables, the mean as a
  // dashed line across each slot; several series share each slot, but
  // the observations of a prototype are ticks across its bars. The bars of
  // the other variables are dimmed when one is highlighted, or grey bars
  // are drawn in the colour of the highlights
  function bars(series, meta) {
    var s = setting(series, meta);
    var height = Math.round(0.6 * s.size);
    var svg = element("svg", {});
    var slot = slots(s, svg, height);
    var drawn = s.members ? series.slice(0, 1) : series;
    var width = 0.8 * slot / drawn.length;
    var colours = asArray(meta.colours);
    var coloured = colours.length === s.n;
    drawn.forEach(function(values, k) {
      for (var i = 0; i < s.n; i++) {
        var top = height * (1 - s.value(values[i]));
        var chosen = i === s.highlight;
        var bar = {
          x: (i + 0.1) * slot + k * width, y: top, width: width,
          height: height - top,
          fill: coloured ? colours[i] : (chosen ? accent : "#A6A6A6")
        };
        if (coloured && s.highlight >= 0 && !chosen) {
          bar["fill-opacity"] = 0.3;
        }
        svg.appendChild(element("rect", bar));
      }
    });
    series.slice(drawn.length).forEach(function(values) {
      for (var i = 0; i < s.n; i++) {
        var y = height * (1 - s.value(values[i]));
        svg.appendChild(element("line", {
          x1: (i + 0.1) * slot, y1: y, x2: (i + 0.9) * slot, y2: y,
          stroke: "rgba(0, 0, 0, 0.35)"
        }));
      }
    });
    svg.appendChild(element("line", {
      x1: 0, y1: height, x2: s.size, y2: height, stroke: "#595959"
    }));
    for (var j = 0; j < s.mean.length; j++) {
      var y = height * (1 - s.value(s.mean[j]));
      svg.appendChild(element("line", {
        x1: j * slot, y1: y, x2: (j + 1) * slot, y2: y, stroke: "#000000",
        "stroke-dasharray": "3,2"
      }));
    }
    return svg;
  }

  // tests: the test values of the description of a group, one horizontal
  // bar per variable or level from the zero line, red above the mean and
  // blue below, pale within the threshold (the dashed lines); the values
  // are in thousandths of the largest one
  function tests(series, meta) {
    var values = series[0];
    var n = values.length;
    var names = asArray(meta.variables);
    var size = Number(meta.size) > 0 ? Number(meta.size) : 120;
    var threshold = Number(meta.threshold) || 0;
    var row = 13;
    var height = n * row;
    var centre = size / 2;
    var svg = element("svg", {});
    for (var i = 0; i < n; i++) {
      var value = (Number(values[i]) || 0) / 1000;
      var strong = Math.abs(value) >= threshold;
      var length = Math.abs(value) * centre;
      svg.appendChild(element("rect", {
        x: value > 0 ? centre : centre - length, y: i * row + 2,
        width: length, height: row - 4,
        fill: value > 0 ? "#B2182B" : "#2166AC",
        "fill-opacity": strong ? 1 : 0.35
      }));
      if (names.length === n) {
        // the names of the strong values in bold black
        var bold = strong && value !== 0;
        name(svg, names[i], -4, (i + 0.5) * row, {
          "text-anchor": "end", "dominant-baseline": "middle",
          fill: bold ? "#000000" : "#595959"
        }, bold, 24);
      }
    }
    svg.appendChild(element("line", {
      x1: centre, y1: 0, x2: centre, y2: height, stroke: "#595959"
    }));
    if (threshold > 0 && threshold <= 1) {
      [-1, 1].forEach(function(side) {
        var x = centre + side * threshold * centre;
        svg.appendChild(element("line", {
          x1: x, y1: 0, x2: x, y2: height, stroke: meanColour,
          "stroke-dasharray": "3,2"
        }));
      });
    }
    svg.frame = [0, 0, size, height];
    return svg;
  }

  var glyphs = {stars: stars, lines: lines, bars: bars, tests: tests};

  // the size of a glyph, names included, once it is in the page
  function fit(svg) {
    var bounds = svg.getBBox();
    var frame = svg.frame;
    var x0 = Math.min(bounds.x, frame[0]) - 2;
    var y0 = Math.min(bounds.y, frame[1]) - 2;
    var x1 = Math.max(bounds.x + bounds.width, frame[2]) + 2;
    var y1 = Math.max(bounds.y + bounds.height, frame[3]) + 2;
    svg.setAttribute("viewBox", [x0, y0, x1 - x0, y1 - y0].join(" "));
    svg.setAttribute("width", x1 - x0);
    svg.setAttribute("height", y1 - y0);
    return x1 - x0;
  }

  function place() {
    var gap = 14;
    var left = pointer.x + gap;
    var top = pointer.y + gap;
    if (left + box.offsetWidth > window.innerWidth) {
      left = pointer.x - gap - box.offsetWidth;
    }
    if (top + box.offsetHeight > window.innerHeight) {
      top = pointer.y - gap - box.offsetHeight;
    }
    box.style.left = Math.max(0, left) + "px";
    box.style.top = Math.max(0, top) + "px";
  }

  // the text, then the glyph centred below it; the text wraps at the
  // width of the glyph
  function show(text, series, meta) {
    box.innerHTML = "";
    var body = document.createElement("div");
    body.innerHTML = text;
    box.appendChild(body);
    box.style.maxWidth = minWidth + "px";
    box.style.display = "block";
    if (series.length > 0 && series[0].length > 0) {
      var draw = glyphs[meta.glyph] || stars;
      var svg = draw(series, meta);
      svg.style.display = "block";
      svg.style.margin = "6px auto 2px";
      box.appendChild(svg);
      box.style.maxWidth = Math.max(fit(svg), minWidth) + "px";
    }
    place();
  }

  function hide() {
    box.style.display = "none";
  }

  el.addEventListener("mousemove", function(event) {
    pointer.x = event.clientX;
    pointer.y = event.clientY;
    if (box.style.display !== "none") {
      place();
    }
  });
  // a tap gives no mousemove: the tooltip of a tap (plotly-touch.js) is
  // placed at the finger
  el.addEventListener("pointerdown", function(event) {
    pointer.x = event.clientX;
    pointer.y = event.clientY;
  }, true);
  el.addEventListener("mouseleave", hide);
  // the box is fixed on the screen: it would stay there as the page scrolls
  window.addEventListener("scroll", hide, {passive: true});
  el.on("plotly_unhover", hide);
  el.on("plotly_hover", function(data) {
    var point = data.points && data.points[0];
    var trace = point && point.data;
    if (!trace || !trace.meta || trace.meta.tooltip !== "glyph") {
      hide();
      return;
    }
    // the events of the 3D scenes have no position: the last move gives it
    if (data.event && data.event.clientX !== undefined) {
      pointer.x = data.event.clientX;
      pointer.y = data.event.clientY;
    }
    var index = point.pointNumber;
    var texts = asArray(trace.hovertext);
    var custom = asArray(trace.customdata);
    var series = seriesOf(custom.length === 1 ? custom[0] : custom[index]);
    var meta = trace.meta;
    // the observations of the unit of the point, held once by the figure
    var members = el.layout.meta && el.layout.meta.members;
    if (members && meta.unit_of !== undefined && series.length > 0) {
      var units = asArray(meta.unit_of);
      var unit = units.length === 1 ? units[0] : units[index];
      var observed = unit ? seriesOf(asArray(members)[unit - 1]) : [];
      if (observed.length > 0) {
        series = series.concat(observed);
        meta = Object.assign({}, meta, {members: true});
      }
    }
    show(texts.length === 1 ? texts[0] : texts[index], series, meta);
  });
}
