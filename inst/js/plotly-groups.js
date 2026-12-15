// Groups of the units of the figures of som_plotly(): the menu of the groups
// of a linked map, and the changes of the groups made by the slider of the
// partitions of super-clusters (plotly-partitions.js) or by the editor of
// the groups (plotly-editor.js).
//
// The trace of the linked observations carries their keys in key, the group
// of crosstalk in set and the group of the unit of each observation in
// meta.groups. The menu named "yasomi-groups" only emits an event (method
// "skip"): choosing a group selects the observations of its units, in the
// other views and on the map itself, and "no group" clears the selection.
// The menu follows the selection made in any view: it shows the group whose
// observations are exactly those selected, or "no group". A selection is
// cleared by null, as the figures of plotly do (crosstalk's clear() sends
// undefined, which they reject).
//
// el.yasomiGroups.set(labels, groups, insert) changes the groups: labels
// gives the group of each unit (null for none) and groups the names of the
// groups, in the order of the menu. The tooltips of the traces, and those
// that the menus restyle (the component planes), give the group of their
// unit after ", group " in the line below their title, "<b>Unit i</b>";
// insert adds it to the tooltips without one. With the units of the
// observations in meta.units, the menu of the groups lists the new groups.
// This function is called by htmlwidgets::onRender() when the figure is
// drawn.
function(el, x) {
  if (el.yasomiGroups) {
    return;
  }
  var escape = function(text) {
    return String(text).replace(/&/g, "&amp;").replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  };
  var title = /^<b>Unit (\d+)<\/b><br>/;
  var withGroup = function(text, labels, insert) {
    var unit = typeof text === "string" ? title.exec(text) : null;
    if (unit === null) {
      return text;
    }
    // the group ends the line below the title, after the number of
    // observations: the names of the observations come after it
    var start = unit[0].length;
    var end = text.indexOf("<br>", start);
    if (end < 0) {
      end = text.length;
    }
    var line = text.slice(start, end);
    var at = line.indexOf(", group ");
    if (at < 0 && !insert) {
      return text;
    }
    if (at >= 0) {
      line = line.slice(0, at);
    }
    var label = labels[Number(unit[1]) - 1];
    if (label !== null && label !== undefined) {
      line += ", group " + escape(label);
    }
    return text.slice(0, start) + line + text.slice(end);
  };
  var withGroups = function(texts, labels, insert) {
    if (!Array.isArray(texts)) {
      return withGroup(texts, labels, insert);
    }
    return texts.map(function(text) {
      return withGroups(text, labels, insert);
    });
  };
  var linked = null;
  for (var i = 0; i < x.data.length; i++) {
    var meta = x.data[i].meta;
    if (x.data[i].set && meta && meta.groups) {
      linked = x.data[i];
    }
  }
  // the keys of the observations of each group
  var keys = {};
  var setKeys = function(groupOf) {
    keys = {};
    for (var i = 0; i < linked.key.length; i++) {
      var group = groupOf(i);
      if (group !== null && group !== undefined) {
        (keys[group] = keys[group] || []).push(String(linked.key[i]));
      }
    }
  };
  var selection = null;
  // the keys of a group against those selected, which other views may
  // repeat (the points that plotly::highlight() adds over the selected ones
  // carry their keys)
  var sameKeys = function(a, b) {
    var seen = {};
    a.forEach(function(key) { seen[key] = true; });
    var chosen = {};
    b.forEach(function(key) { chosen[String(key)] = true; });
    var keys = Object.keys(chosen);
    return keys.length === a.length && keys.every(function(key) {
      return seen[key];
    });
  };
  // the menus show the group whose observations are those selected
  var follow = function(chosen) {
    var menus = el.layout.updatemenus || [];
    var update = {};
    for (var m = 0; m < menus.length; m++) {
      if (menus[m].name !== "yasomi-groups") {
        continue;
      }
      var active = 0;
      menus[m].buttons.forEach(function(button, b) {
        var group = button.args[0];
        if (chosen.length > 0 && group !== null && keys[group] &&
            sameKeys(keys[group], chosen)) {
          active = b;
        }
      });
      if (menus[m].active !== active) {
        update["updatemenus[" + m + "].active"] = active;
      }
    }
    if (Object.keys(update).length > 0) {
      return Plotly.relayout(el, update);
    }
  };
  if (linked !== null) {
    setKeys(function(i) { return linked.meta.groups[i]; });
    selection = new crosstalk.SelectionHandle(linked.set);
    el.on("plotly_buttonclicked", function(event) {
      if (!event.menu || event.menu.name !== "yasomi-groups") {
        return;
      }
      var group = event.button.args[0];
      selection.set(
        group === null || group === undefined ? null : keys[group]
      );
    });
    selection.on("change", function(event) {
      follow(event.value || []);
    });
  }
  el.yasomiGroups = {
    set: function(labels, groups, insert) {
      var tipped = [];
      var texts = [];
      el.data.forEach(function(trace, i) {
        if (trace.hovertext !== undefined) {
          tipped.push(i);
          texts.push(withGroups(trace.hovertext, labels, insert));
        }
      });
      var update = {};
      (el.layout.updatemenus || []).forEach(function(menu, m) {
        (menu.buttons || []).forEach(function(button, b) {
          var restyle = button.args && button.args[0];
          if (restyle && restyle.hovertext !== undefined) {
            var args = button.args.slice();
            args[0] = Object.assign({}, restyle, {
              hovertext: withGroups(restyle.hovertext, labels, insert)
            });
            update["updatemenus[" + m + "].buttons[" + b + "].args"] = args;
          }
        });
        if (menu.name === "yasomi-groups" && linked !== null &&
            linked.meta.units) {
          var buttons = [{method: "skip", label: "no group", args: [null]}];
          groups.forEach(function(group) {
            buttons.push({
              method: "skip", label: "group " + escape(group), args: [group]
            });
          });
          update["updatemenus[" + m + "].buttons"] = buttons;
          update["updatemenus[" + m + "].active"] = 0;
        }
      });
      if (linked !== null && linked.meta.units) {
        setKeys(function(i) {
          var unit = linked.meta.units[i];
          return unit === null ? null : labels[unit - 1];
        });
      }
      var done = [];
      if (tipped.length > 0) {
        done.push(Plotly.restyle(el, {hovertext: texts}, tipped));
      }
      if (Object.keys(update).length > 0) {
        done.push(Plotly.relayout(el, update));
      }
      return Promise.all(done).then(function() {
        if (selection !== null) {
          return follow(selection.value || []);
        }
      });
    }
  };
}
