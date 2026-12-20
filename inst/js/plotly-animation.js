// The animation of the training of som_plotly(type = "projection",
// animate = TRUE) (#92). plotly R writes every number with 17 digits: the
// positions of the prototypes of each assignment come as integers, on a
// lattice of origin data.origin and of step data.step, from which this
// script builds the frames of plotly.js (the prototypes, and the edges
// between the units data.from and data.to), which the slider and the
// buttons of the figure play.
function(el, x, data) {
  var asArray = function(value) {
    return value === null || value === undefined ? [] :
      Array.isArray(value) ? value : [value];
  };
  var from = asArray(data.from);
  var to = asArray(data.to);
  var hasEdges = data.edges !== null && data.edges !== undefined;
  var traces = hasEdges ? [data.edges, data.prototypes] : [data.prototypes];
  var decode = function(values, axis) {
    return asArray(values).map(function(value) {
      return data.origin[axis] + data.step * value;
    });
  };
  var frames = asArray(data.positions).map(function(coded, k) {
    var px = decode(coded.x, 0);
    var py = decode(coded.y, 1);
    var frame = [{x: px, y: py}];
    if (hasEdges) {
      var lx = [];
      var ly = [];
      for (var e = 0; e < from.length; e++) {
        lx.push(px[from[e]], px[to[e]], null);
        ly.push(py[from[e]], py[to[e]], null);
      }
      frame.unshift({x: lx, y: ly});
    }
    return {name: String(k + 1), data: frame, traces: traces};
  });
  Plotly.addFrames(el, frames);
}
