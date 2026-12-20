// Rotation of a ring, a cylinder or a torus in the displays on the grid of
// som_plotly() (#164). A button of the toolbar turns the rotation mode on:
// dragging the map (a mouse, or one finger) moves its units around the
// directions in which it wraps, by whole columns and rows, as with_shift()
// does before the figure is built; another button takes the map back to
// the shift of the figure.
//
// layout.meta.rotation gives the grid: xdim, ydim, whether its rows
// alternate (hexagonal), the directions that wrap, the shift of the figure
// (start, columns and rows) and the positions of the units in the layout
// of som_grid() (x and y, unshifted). A shift moves unit u to the position
// of the unit target(u) of that layout, as shift_grid() does.
//
// Every element of the figure follows a unit: the points of the traces
// with meta.unit_of (the tooltips, the labels) or meta.units (the
// observations of a linked map) follow theirs, the other points the
// nearest unit; the pieces of the traces of lines (separated by null) and
// the paths of the shapes follow the unit nearest their centre, and each
// unit when several are nearest (the sides between cells): such a piece is
// drawn once per unit, the copies coinciding until the cut passes between
// the units. The values between neighbours of the full u-matrix are
// periodic (see u_matrix_plotly()): their cells (shapes named
// "yasomi-periodic") and their tooltips (the points without unit of a
// trace whose meta.periodic is true) are translated as the whole map,
// then drawn at all their copies along the periods within the frame of
// the units widened by layout.meta.periodic.margin, as u_matrix() does;
// the arrays of the points of such a trace are reindexed. The geometry of
// each element is kept as the figure drew it, with the shift at which it
// was drawn: a shift places the elements from it, without accumulating
// errors. The shapes in the arguments of the menus (the cells of the
// component planes) move with the map. The scripts that draw elements
// from the layout of the figure (the vertices of the highlight, the
// borders of the editor) call el.yasomiRotation.rebase() once drawn.
//
// This function is called by htmlwidgets::onRender() when the figure is
// drawn; el.yasomiRotation serves the toolbar and the checks of the page.
function(el, x) {
  if (el.yasomiRotation) {
    return;
  }
  var spec = el.layout.meta && el.layout.meta.rotation;
  if (!spec) {
    return;
  }

  // jsonlite writes a vector of length one as a scalar
  function asArray(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value : [value];
  }
  function mod(a, n) {
    return ((a % n) + n) % n;
  }

  var xdim = spec.xdim;
  var ydim = spec.ydim;
  var size = xdim * ydim;
  var hexagonal = spec.hexagonal;
  var wrap = asArray(spec.wrap);
  var start = asArray(spec.start);
  var latticeX = asArray(spec.x);
  var latticeY = asArray(spec.y);
  var height = hexagonal ? Math.sqrt(3) / 2 : 1;
  // the rows of a hexagonal grid that wraps vertically only move by two:
  // one row would move them half a column along a direction that does not
  // wrap
  var rowStep = hexagonal && wrap[1] && !wrap[0] ? 2 : 1;

  // the index of the position of unit u (from 0) when the units are
  // shifted by `by` columns and rows, as shift_grid()
  function target(u, by) {
    var columns = mod(by[0], xdim);
    var rows = mod(by[1], ydim);
    var column = u % xdim;
    var row = Math.floor(u / xdim);
    var newRow = mod(row - rows, ydim);
    if (hexagonal) {
      column = mod(
        column + (row % 2) / 2 + (rows % 2) / 2 - (newRow % 2) / 2, xdim
      );
    }
    return newRow * xdim + mod(column + columns, xdim);
  }

  // the positions of the units under a shift of the page (added to the
  // shift of the figure)
  function positions(shift) {
    var by = [start[0] + shift[0], start[1] + shift[1]];
    var result = new Array(size);
    for (var u = 0; u < size; u++) {
      var t = target(u, by);
      result[u] = [latticeX[t], latticeY[t]];
    }
    return result;
  }

  // the periods of the map along the directions that wrap, 0 otherwise
  var periods = [wrap[0] ? xdim : 0, wrap[1] ? ydim * height : 0];
  var periodic = el.layout.meta.periodic;
  var margin = periodic ? asArray(periodic.margin) : [0.5, height / 2];

  // the frame of the units, widened by the margin; a copy is on its border
  // or at least a quarter of a spacing away from it: the tolerance covers
  // the rounding of the positions of the units (1e-6) and of the paths of
  // the shapes (1e-4)
  function frameOf(units) {
    var frame = [Infinity, -Infinity, Infinity, -Infinity];
    units.forEach(function(position) {
      frame[0] = Math.min(frame[0], position[0]);
      frame[1] = Math.max(frame[1], position[0]);
      frame[2] = Math.min(frame[2], position[1]);
      frame[3] = Math.max(frame[3], position[1]);
    });
    return [
      frame[0] - margin[0] - 1e-3, frame[1] + margin[0] + 1e-3,
      frame[2] - margin[1] - 1e-3, frame[3] + margin[1] + 1e-3
    ];
  }

  // the copies of a point along the periods within a frame
  function frameCopies(frame, px, py) {
    var found = [];
    var range = [periods[0] ? 2 : 0, periods[1] ? 2 : 0];
    for (var kx = -range[0]; kx <= range[0]; kx++) {
      for (var ky = -range[1]; ky <= range[1]; ky++) {
        var cx = px + kx * periods[0];
        var cy = py + ky * periods[1];
        if (cx >= frame[0] && cx <= frame[1] && cy >= frame[2] &&
          cy <= frame[3]) {
          found.push([cx, cy]);
        }
      }
    }
    return found;
  }

  // a key of the position of a point modulo the periods
  function periodicKey(px, py) {
    function reduced(value, period) {
      if (!period) {
        return value;
      }
      var r = mod(value, period);
      return r > period - 1e-6 ? r - period : r;
    }
    return Math.round(reduced(px, periods[0]) * 1e4) + "," +
      Math.round(reduced(py, periods[1]) * 1e4);
  }

  // the translation of the map from the shift `from` to the shift `to`:
  // the same for every unit, modulo the periods
  function translation(from, to) {
    var before = positions(from)[0];
    var after = positions(to)[0];
    return [after[0] - before[0], after[1] - before[1]];
  }

  // the units nearest a point, all of them within a thousandth of a unit
  // spacing of the nearest one
  function nearestUnits(units, px, py) {
    var best = Infinity;
    var distances = new Array(size);
    for (var u = 0; u < size; u++) {
      var dx = units[u][0] - px;
      var dy = units[u][1] - py;
      distances[u] = Math.sqrt(dx * dx + dy * dy);
      if (distances[u] < best) {
        best = distances[u];
      }
    }
    var found = [];
    for (var v = 0; v < size; v++) {
      if (distances[v] <= best + 1e-3) {
        found.push(v);
      }
    }
    return found;
  }

  // the centre of a piece, its last vertex left out when it closes it
  function centre(xs, ys) {
    var n = xs.length;
    if (n > 1 && xs[n - 1] === xs[0] && ys[n - 1] === ys[0]) {
      n--;
    }
    var cx = 0;
    var cy = 0;
    for (var i = 0; i < n; i++) {
      cx += xs[i];
      cy += ys[i];
    }
    return [cx / n, cy / n];
  }

  function isMissing(value) {
    return value === null || value === undefined ||
      (typeof value === "number" && isNaN(value));
  }

  // the pieces of a trace of lines, separated by null, identical ones once
  function pieces(xs, ys) {
    var result = [];
    var seen = {};
    var px = [];
    var py = [];
    function close() {
      if (px.length > 0) {
        var key = px.join(",") + ";" + py.join(",");
        if (!seen[key]) {
          seen[key] = true;
          result.push({x: px, y: py});
        }
      }
      px = [];
      py = [];
    }
    for (var i = 0; i < xs.length; i++) {
      if (isMissing(xs[i]) || isMissing(ys[i])) {
        close();
      } else {
        px.push(xs[i]);
        py.push(ys[i]);
      }
    }
    close();
    return result;
  }

  // the units of the points of a trace, from its meta, or null
  function pointUnits(trace, n) {
    var meta = trace.meta || {};
    var units = asArray(meta.unit_of);
    if (units.length !== n) {
      units = asArray(meta.units);
    }
    return units.length === n ? units : null;
  }

  // the attributes of a trace with one value per point, by their names in
  // a restyle
  function pointArrays(trace, n) {
    var found = {};
    ["hovertext", "text", "customdata", "ids"].forEach(function(key) {
      if (Array.isArray(trace[key]) && trace[key].length === n) {
        found[key] = trace[key].slice();
      }
    });
    var marker = trace.marker || {};
    ["color", "size", "symbol", "opacity"].forEach(function(key) {
      if (Array.isArray(marker[key]) && marker[key].length === n) {
        found["marker." + key] = marker[key].slice();
      }
    });
    return found;
  }
  function attribute(trace, key) {
    return key.split(".").reduce(function(value, part) {
      return value ? value[part] : undefined;
    }, trace);
  }

  // the geometry of a trace of periodic points as drawn under `shift`: the
  // points of the units, and one point of each class modulo the periods
  function periodicSnapshot(trace, shift) {
    var xs = asArray(trace.x).slice();
    var ys = asArray(trace.y).slice();
    var n = xs.length;
    var given = pointUnits(trace, n) || [];
    var fixed = [];
    var classes = [];
    var seen = {};
    for (var i = 0; i < n; i++) {
      if (isMissing(xs[i]) || isMissing(ys[i])) {
        continue;
      }
      if (!isMissing(given[i])) {
        fixed.push({index: i, unit: given[i] - 1});
        continue;
      }
      var key = periodicKey(xs[i], ys[i]);
      if (!seen[key]) {
        seen[key] = true;
        classes.push(i);
      }
    }
    return {
      shift: shift, periodic: true, x: xs, y: ys, fixed: fixed,
      classes: classes, arrays: pointArrays(trace, n), meta: trace.meta
    };
  }
  function placedPeriodic(state, shift) {
    var before = positions(state.shift);
    var after = positions(shift);
    var move = translation(state.shift, shift);
    var frame = frameOf(after);
    var order = [];
    var xs = [];
    var ys = [];
    state.fixed.forEach(function(item) {
      order.push(item.index);
      xs.push(state.x[item.index] + after[item.unit][0] - before[item.unit][0]);
      ys.push(state.y[item.index] + after[item.unit][1] - before[item.unit][1]);
    });
    state.classes.forEach(function(i) {
      frameCopies(
        frame, state.x[i] + move[0], state.y[i] + move[1]
      ).forEach(function(point) {
        order.push(i);
        xs.push(point[0]);
        ys.push(point[1]);
      });
    });
    var arrays = {};
    Object.keys(state.arrays).forEach(function(key) {
      arrays[key] = order.map(function(i) {
        return state.arrays[key][i];
      });
    });
    var meta = Object.assign({}, state.meta);
    var units = asArray(meta.unit_of);
    if (units.length === state.x.length) {
      meta.unit_of = order.map(function(i) {
        return units[i];
      });
    }
    arrays.meta = meta;
    return {x: xs, y: ys, arrays: arrays};
  }

  // the geometry of a trace as drawn under `shift`, with the units that
  // its points or pieces follow
  function snapshot(trace, shift) {
    if (trace.meta && trace.meta.periodic) {
      return periodicSnapshot(trace, shift);
    }
    var units = positions(shift);
    var xs = asArray(trace.x).slice();
    var ys = asArray(trace.y).slice();
    var mode = trace.mode || "";
    var given = pointUnits(trace, xs.length);
    var lines = trace.fill === "toself" || mode.indexOf("lines") >= 0;
    if (lines && !given) {
      var drawn = pieces(xs, ys).map(function(piece) {
        var c = centre(piece.x, piece.y);
        piece.units = nearestUnits(units, c[0], c[1]);
        return piece;
      });
      return {shift: shift, pieces: drawn};
    }
    var anchors = xs.map(function(value, i) {
      if (isMissing(value) || isMissing(ys[i])) {
        return null;
      }
      var unit = given ? given[i] : null;
      // the units of meta are numbered from 1
      return isMissing(unit) ? nearestUnits(units, value, ys[i])[0] : unit - 1;
    });
    return {shift: shift, x: xs, y: ys, anchors: anchors};
  }

  // the coordinates of a trace under `shift`, with the arrays of its
  // points when they change
  function placed(state, shift) {
    if (state.periodic) {
      return placedPeriodic(state, shift);
    }
    var before = positions(state.shift);
    var after = positions(shift);
    function moved(u, k) {
      return after[u][k] - before[u][k];
    }
    if (state.pieces) {
      var xs = [];
      var ys = [];
      state.pieces.forEach(function(piece) {
        piece.units.forEach(function(u) {
          var dx = moved(u, 0);
          var dy = moved(u, 1);
          for (var i = 0; i < piece.x.length; i++) {
            xs.push(piece.x[i] + dx);
            ys.push(piece.y[i] + dy);
          }
          xs.push(null);
          ys.push(null);
        });
      });
      return {x: xs, y: ys};
    }
    return {
      x: state.x.map(function(value, i) {
        var u = state.anchors[i];
        return u === null ? value : value + moved(u, 0);
      }),
      y: state.y.map(function(value, i) {
        var u = state.anchors[i];
        return u === null ? value : value + moved(u, 1);
      })
    };
  }

  // the vertices of the path of a shape ("M x,y L x,y ... Z")
  function pathPoints(path) {
    var numbers = path.match(/-?[0-9.]+(e-?[0-9]+)?/g) || [];
    var xs = [];
    var ys = [];
    for (var i = 0; i + 1 < numbers.length; i += 2) {
      xs.push(Number(numbers[i]));
      ys.push(Number(numbers[i + 1]));
    }
    return {x: xs, y: ys};
  }
  function pathOf(xs, ys) {
    return "M" + xs.map(function(value, i) {
      return value.toFixed(4) + "," + ys[i].toFixed(4);
    }).join("L") + "Z";
  }
  function onMap(shape) {
    return shape.type === "path" && (shape.xref || "x") === "x" &&
      (shape.yref || "y") === "y";
  }

  // the shapes of a list as drawn under `shift`, the shapes of the map
  // with the units they follow, identical ones once, and the periodic ones
  // once per class modulo the periods
  function shapeSnapshot(shapes, shift) {
    var units = positions(shift);
    var seen = {};
    var kept = [];
    asArray(shapes).forEach(function(shape) {
      if (!onMap(shape)) {
        kept.push({shape: shape});
        return;
      }
      var points = pathPoints(shape.path);
      var c = centre(points.x, points.y);
      var copies = shape.name === "yasomi-periodic";
      var key = (copies ? periodicKey(c[0], c[1]) : shape.path) + ";" +
        shape.fillcolor;
      if (seen[key]) {
        return;
      }
      seen[key] = true;
      var item = {shape: shape, x: points.x, y: points.y, centre: c};
      if (copies) {
        item.periodic = true;
      } else {
        item.units = nearestUnits(units, c[0], c[1]);
      }
      kept.push(item);
    });
    return {shift: shift, shapes: kept};
  }
  function moved(item, dx, dy) {
    return Object.assign({}, item.shape, {
      path: pathOf(
        item.x.map(function(value) {
          return value + dx;
        }),
        item.y.map(function(value) {
          return value + dy;
        })
      )
    });
  }
  function placedShapes(state, shift) {
    var before = positions(state.shift);
    var after = positions(shift);
    var move = translation(state.shift, shift);
    var frame = frameOf(after);
    var result = [];
    state.shapes.forEach(function(item) {
      if (item.periodic) {
        frameCopies(
          frame, item.centre[0] + move[0], item.centre[1] + move[1]
        ).forEach(function(point) {
          result.push(moved(
            item, point[0] - item.centre[0], point[1] - item.centre[1]
          ));
        });
        return;
      }
      if (!item.units) {
        result.push(item.shape);
        return;
      }
      item.units.forEach(function(u) {
        result.push(moved(
          item, after[u][0] - before[u][0], after[u][1] - before[u][1]
        ));
      });
    });
    return result;
  }

  var shift = [0, 0];
  // what each trace drew, the coordinates written last
  var traces = [];
  var written = [];
  var rebased = {};
  var layoutShapes = null;
  var writtenShapes = null;
  var menuShapes = null;

  // the shapes in the arguments of the menus
  function menuArgs() {
    var found = [];
    asArray(el.layout.updatemenus).forEach(function(menu) {
      asArray(menu.buttons).forEach(function(button) {
        asArray(button.args).forEach(function(arg) {
          if (arg && typeof arg === "object" && Array.isArray(arg.shapes)) {
            found.push(arg);
          }
        });
      });
    });
    return found;
  }

  // whether a trace was changed since its elements were written
  function changed(trace, i) {
    if (!written[i]) {
      return true;
    }
    return Object.keys(written[i]).some(function(key) {
      return key !== "meta" && attribute(trace, key) !== written[i][key];
    });
  }

  // the elements placed under the shift `next`; `only`, the indices of
  // the traces to place alone
  function apply(next, only) {
    var previous = shift;
    shift = next;
    var indices = [];
    var values = [];
    el.data.forEach(function(trace, i) {
      if (only && only.indexOf(i) < 0) {
        return;
      }
      if (!trace.x || !trace.y || (trace.type && trace.type !== "scatter" &&
        trace.type !== "scattergl")) {
        return;
      }
      if (!traces[i] || changed(trace, i) || rebased[i]) {
        traces[i] = snapshot(trace, rebased[i] ? [0, 0] : previous);
        delete rebased[i];
      }
      var coordinates = placed(traces[i], shift);
      written[i] = Object.assign(
        {x: coordinates.x, y: coordinates.y}, coordinates.arrays || {}
      );
      indices.push(i);
      values.push(written[i]);
    });
    // the attributes of each trace, undefined (unchanged) for the traces
    // without them
    var update = {};
    values.forEach(function(attributes, k) {
      Object.keys(attributes).forEach(function(key) {
        if (!update[key]) {
          update[key] = values.map(function() {
            return undefined;
          });
        }
        update[key][k] = attributes[key];
      });
    });
    var relayout = {};
    if (only) {
      Plotly.restyle(el, update, indices);
      return;
    }
    if (el.layout.shapes) {
      if (!layoutShapes || writtenShapes !== el.layout.shapes) {
        layoutShapes = shapeSnapshot(el.layout.shapes, previous);
      }
      writtenShapes = placedShapes(layoutShapes, shift);
      relayout.shapes = writtenShapes;
    }
    // the shapes of the menus, moved in place: a button draws them as the
    // map is shifted
    var args = menuArgs();
    if (!menuShapes) {
      menuShapes = args.map(function(arg) {
        return shapeSnapshot(arg.shapes, previous);
      });
    }
    args.forEach(function(arg, k) {
      if (menuShapes[k]) {
        arg.shapes = placedShapes(menuShapes[k], shift);
      }
    });
    // one redraw
    Plotly.update(el, indices.length > 0 ? update : {}, relayout, indices);
  }

  // the shift of the page, normalised over the periods of the grid
  function normalised(by) {
    return [
      wrap[0] ? mod(by[0], xdim) : 0,
      wrap[1] ? mod(by[1], ydim) : 0
    ];
  }
  function rotate(by) {
    var next = normalised(by);
    if (next[0] === shift[0] && next[1] === shift[1]) {
      return;
    }
    apply(next);
  }

  // the shift nearest a translation of the map from the shift `from`: the
  // rows first, then the columns, which the rows of a hexagonal grid move
  // by half a column
  function snapped(from, dx, dy) {
    var rows = wrap[1] ? rowStep * Math.round(dy / (height * rowStep)) : 0;
    var columns = 0;
    if (wrap[0]) {
      var half = hexagonal ?
        (mod(start[1] + from[1] + rows, 2) - mod(start[1] + from[1], 2)) / 2 :
        0;
      columns = Math.round(dx - half);
    }
    return [from[0] + columns, from[1] + rows];
  }

  // the rotation mode, turned on by the toolbar
  var active = false;
  var dragmode = null;
  var title = "Rotate the map";
  function markButton() {
    var button = el.querySelector(".modebar-btn[data-title='" + title + "']");
    if (button) {
      button.classList.toggle("active", active);
    }
  }
  function toggle(on) {
    active = on === undefined ? !active : on;
    if (active) {
      dragmode = el.layout.dragmode;
      Plotly.relayout(el, {dragmode: false});
    } else {
      Plotly.relayout(el, {dragmode: dragmode === undefined ? null : dragmode});
    }
    markButton();
  }
  // plotly draws the toolbar again after its changes, and the script of
  // touch screens after each gesture of the toolbar
  el.on("plotly_afterplot", markButton);
  el.on("plotly_relayout", function() {
    setTimeout(markButton, 0);
  });

  // a drag on the plot moves the units
  var drag = null;
  function dataPoint(event) {
    var box = el.querySelector(".nsewdrag").getBoundingClientRect();
    var xa = el._fullLayout.xaxis;
    var ya = el._fullLayout.yaxis;
    return [
      xa.p2l(event.clientX - box.left), ya.p2l(event.clientY - box.top)
    ];
  }
  el.addEventListener("pointerdown", function(event) {
    if (!active || !event.isPrimary || drag) {
      return;
    }
    var area = el.querySelector(".nsewdrag");
    if (!area || !area.contains(event.target)) {
      return;
    }
    drag = {id: event.pointerId, from: shift.slice(), at: dataPoint(event)};
    event.preventDefault();
  });
  window.addEventListener("pointermove", function(event) {
    if (!drag || event.pointerId !== drag.id) {
      return;
    }
    var point = dataPoint(event);
    rotate(snapped(
      drag.from, point[0] - drag.at[0], point[1] - drag.at[1]
    ));
  });
  function end(event) {
    if (drag && event.pointerId === drag.id) {
      drag = null;
    }
  }
  window.addEventListener("pointerup", end);
  window.addEventListener("pointercancel", end);
  // no scrolling of the page under a finger that moves the map
  el.addEventListener("touchmove", function(event) {
    if (drag) {
      event.preventDefault();
    }
  }, {passive: false});

  el.yasomiRotation = {
    toggle: toggle,
    rotate: rotate,
    reset: function() {
      rotate([0, 0]);
    },
    // the traces drawn again from the layout of the figure
    rebase: function(indices) {
      indices = asArray(indices);
      indices.forEach(function(i) {
        rebased[i] = true;
      });
      if (indices.length > 0 && (shift[0] !== 0 || shift[1] !== 0)) {
        apply(shift, indices);
      }
    },
    state: function() {
      return {shift: shift.slice(), active: active};
    },
    positions: positions,
    snapped: snapped
  };
}
