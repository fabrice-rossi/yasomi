// Tooltips of the figures of som_plotly() that draw the prototypes as
// glyphs: plotly.js writes only text in its own tooltips. The points of
// the traces whose meta.tooltip is "glyph" carry the HTML text of their
// tooltip in hovertext (with hoverinfo "none", plotly.js writes none) and
// the rescaled values of the prototype of their unit in customdata (an
// empty array for a point that is not a unit). meta holds the glyph and
// its width in pixels, the rescaled mean of the prototypes, the direction
// of the axes of the stars, the names of the variables (when they are
// few) and the variable to highlight (from 1).
//
// Each glyph is drawn by a function of `glyphs`, which takes the values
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

  function element(name, attributes) {
    var node = document.createElementNS(svgns, name);
    Object.keys(attributes).forEach(function(key) {
      node.setAttribute(key, attributes[key]);
    });
    return node;
  }

  // what every glyph needs: the size, the names (when there is one per
  // variable), the mean and the variable highlighted (from 0, -1 for none)
  function setting(values, meta) {
    var n = values.length;
    var names = asArray(meta.variables);
    var mean = asArray(meta.mean);
    var highlight =
      typeof meta.highlight === "number" ? meta.highlight - 1 : -1;
    return {
      n: n,
      size: Number(meta.size) > 0 ? Number(meta.size) : 120,
      names: names.length === n ? names : [],
      mean: mean.length === n ? mean : [],
      highlight: highlight >= 0 && highlight < n ? highlight : -1,
      value: function(v) {
        return Number(v) || 0;
      }
    };
  }

  function name(svg, text, x, y, attributes, chosen) {
    var label = element("text", Object.assign({
      x: x, y: y, "font-size": 10, fill: chosen ? "#000000" : "#595959",
      "font-weight": chosen ? "bold" : "normal"
    }, attributes));
    label.textContent = text;
    svg.appendChild(label);
  }

  // stars: the axes turn anticlockwise from the right, or clockwise from
  // the top, as the "stars" glyphs of autoplot()
  function stars(values, meta) {
    var s = setting(values, meta);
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
      return v.map(function(value, i) {
        var p = vertex(i, radius * s.value(value));
        return p[0].toFixed(1) + "," + p[1].toFixed(1);
      }).join(" ");
    }
    for (var i = 0; i < s.n; i++) {
      var chosen = i === s.highlight;
      var end = vertex(i, radius);
      svg.appendChild(element("line", {
        x1: 0, y1: 0, x2: end[0], y2: end[1],
        stroke: chosen ? "#000000" : axisColour,
        "stroke-width": chosen ? 1.5 : 1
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
    svg.appendChild(element("polygon", {
      points: points(values), fill: "rgba(0, 0, 0, 0.15)",
      stroke: "#000000", "stroke-linejoin": "round"
    }));
    if (s.highlight >= 0) {
      var dot = vertex(s.highlight, radius * s.value(values[s.highlight]));
      svg.appendChild(element("circle", {
        cx: dot[0], cy: dot[1], r: 2.5, fill: "#000000"
      }));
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

  // lines: a profile over parallel axes, low values at the bottom
  function lines(values, meta) {
    var s = setting(values, meta);
    var height = Math.round(0.6 * s.size);
    var svg = element("svg", {});
    var slot = slots(s, svg, height);
    function points(v) {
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
        stroke: chosen ? "#000000" : axisColour,
        "stroke-width": chosen ? 1.5 : 1
      }));
    }
    if (s.mean.length > 0) {
      svg.appendChild(element("polyline", {
        points: points(s.mean), fill: "none", stroke: meanColour,
        "stroke-dasharray": "3,2"
      }));
    }
    svg.appendChild(element("polyline", {
      points: points(values), fill: "none", stroke: "#000000",
      "stroke-width": 1.5, "stroke-linejoin": "round"
    }));
    if (s.highlight >= 0) {
      svg.appendChild(element("circle", {
        cx: (s.highlight + 0.5) * slot,
        cy: height * (1 - s.value(values[s.highlight])), r: 2.5,
        fill: "#000000"
      }));
    }
    return svg;
  }

  // bars: from the bottom, the mean as a dashed line across each slot
  function bars(values, meta) {
    var s = setting(values, meta);
    var height = Math.round(0.6 * s.size);
    var svg = element("svg", {});
    var slot = slots(s, svg, height);
    for (var i = 0; i < s.n; i++) {
      var top = height * (1 - s.value(values[i]));
      svg.appendChild(element("rect", {
        x: (i + 0.1) * slot, y: top, width: 0.8 * slot, height: height - top,
        fill: i === s.highlight ? "#333333" : "#A6A6A6"
      }));
    }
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

  var glyphs = {stars: stars, lines: lines, bars: bars};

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
  function show(text, values, meta) {
    box.innerHTML = "";
    var body = document.createElement("div");
    body.innerHTML = text;
    box.appendChild(body);
    box.style.maxWidth = minWidth + "px";
    box.style.display = "block";
    if (values.length > 0) {
      var draw = glyphs[meta.glyph] || stars;
      var svg = draw(values, meta);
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
  el.addEventListener("mouseleave", hide);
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
    var custom = trace.customdata;
    var values = asArray(Array.isArray(custom) ? custom[index] : custom);
    show(texts.length === 1 ? texts[0] : texts[index], values, trace.meta);
  });
}
