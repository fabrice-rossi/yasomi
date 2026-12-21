// Buttons switching the glyphs of the "prototypes" and "data" displays of
// som_plotly(). The buttons of the menu named "yasomi-glyphs" carry their
// glyph in args[0], the active one being shown. The traces of the glyphs
// (meta.highlight_role "glyphs" for the lines and the stars, "bars" for
// the bars) carry theirs in meta.glyph: those of the glyph chosen are
// shown, the others hidden, and the tooltips that draw glyphs
// (meta.tooltip "glyph") draw the glyph chosen. Hidden bars keep their
// legend, dimmed (visible "legendonly"): shown and hidden with them, it
// changed the height of the plot, and the map changed its size at each
// switch (#179). The script of the highlight handles the clicks on the
// legend, which never show the bars. The highlight of a variable
// (plotly-highlight.js) then marks the vertices of the glyph chosen.
//
// This function is called by htmlwidgets::onRender() when the figure is
// drawn; el.yasomiGlyphs serves the script of the highlight and the checks
// of the page.
function(el, x) {
  if (el.yasomiGlyphs) {
    return;
  }
  var menuName = "yasomi-glyphs";

  function menuIndex() {
    var menus = el.layout.updatemenus || [];
    for (var m = 0; m < menus.length; m++) {
      if (menus[m].name === menuName) {
        return m;
      }
    }
    return -1;
  }

  function glyphOf(button) {
    return button && button.args ? button.args[0] : null;
  }

  // the glyph shown at first, that of the active button
  var current = null;
  var start = menuIndex();
  if (start >= 0) {
    var menu = el.layout.updatemenus[start];
    current = glyphOf(menu.buttons[menu.active || 0]);
  }

  // the visibility of a trace of a glyph not chosen
  function hidden(trace) {
    var bars = trace.meta.highlight_role === "bars";
    return bars && trace.showlegend === true ? "legendonly" : false;
  }

  function choose(glyph) {
    if (glyph === null || glyph === current) {
      return;
    }
    current = glyph;
    // one restyle; an attribute left undefined for a trace is not changed
    var indices = [];
    var visible = [];
    var metas = [];
    el.data.forEach(function(trace, i) {
      var meta = trace.meta;
      if (!meta) {
        return;
      }
      var role = meta.highlight_role;
      if (role === "glyphs" || role === "bars") {
        indices.push(i);
        visible.push(meta.glyph === glyph ? true : hidden(trace));
        metas.push(undefined);
      } else if (meta.tooltip === "glyph") {
        indices.push(i);
        visible.push(undefined);
        metas.push(Object.assign({}, meta, {glyph: glyph}));
      }
    });
    if (indices.length > 0) {
      Plotly.restyle(el, {visible: visible, meta: metas}, indices);
    }
    if (el.yasomiHighlight) {
      el.yasomiHighlight.refresh();
    }
    // the active button, when the glyph is chosen by a program
    var m = menuIndex();
    if (m >= 0) {
      var buttons = el.layout.updatemenus[m].buttons;
      var active = buttons.map(glyphOf).indexOf(glyph);
      if (active >= 0 && el.layout.updatemenus[m].active !== active) {
        var update = {};
        update["updatemenus[" + m + "].active"] = active;
        Plotly.relayout(el, update);
      }
    }
  }

  el.on("plotly_buttonclicked", function(event) {
    if (!event.menu || event.menu.name !== menuName) {
      return;
    }
    choose(glyphOf(event.button));
  });
  el.yasomiGlyphs = {
    choose: choose,
    current: function() {
      return current;
    }
  };
}
