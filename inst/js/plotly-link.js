// Selections of the linked figures of som_plotly(), shared with the other
// views of the observations through crosstalk by plotly::highlight().
//
// plotly.js 2 keeps the box (or the lasso) of a selection in
// layout.selections and, whenever the figure is redrawn, selects its points
// again with a new plotly_selected event. plotly::highlight() redraws the
// figure at each change of the selection of crosstalk, and turns this event
// into a selection of crosstalk again: two linked figures would send their
// old selections back and forth, until the browser stopped the script. Once
// the selection is made, its box is therefore removed, with the points
// selected by plotly (selectedpoints, which fade the others): the selection
// is shown in every view by the red points of plotly::highlight(). The
// units selected in the editor of the groups (the trace whose meta.editor is
// "units") stay selected: they are its selection.
//
// el.yasomiLink.clear() clears the selection as a double click does (the
// event x.highlight.off): the button of the toolbar calls it. This function
// is called by htmlwidgets::onRender() when the figure is drawn.
function(el, x) {
  if (el.yasomiLink) {
    return;
  }
  var off = x.highlight && x.highlight.off;
  // the traces with selected points, those of the editor included or not
  var selected = function(editor) {
    var indices = [];
    el.data.forEach(function(trace, i) {
      var units = trace.meta && trace.meta.editor === "units";
      if (Array.isArray(trace.selectedpoints) && (editor || !units)) {
        indices.push(i);
      }
    });
    return indices;
  };
  var release = function(editor) {
    var done = [];
    if ((el.layout.selections || []).length > 0) {
      done.push(Plotly.relayout(el, {selections: []}));
    }
    var indices = selected(editor);
    if (indices.length > 0) {
      done.push(Plotly.restyle(el, {selectedpoints: null}, indices));
    }
    return Promise.all(done);
  };
  el.on("plotly_relayout", function(event) {
    if (event && Array.isArray(event.selections) &&
        event.selections.length > 0) {
      release(false);
    }
  });
  el.yasomiLink = {
    clear: function() {
      return release(true).then(function() {
        if (off) {
          el.emit(off, null);
        }
      });
    }
  };
}
