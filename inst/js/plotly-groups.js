// Menu of the groups of the figures of som_plotly() that link their
// observations with other views (link and borders). The trace of the linked
// observations carries their keys in key, the group of crosstalk in set and
// the group of the unit of each observation in meta.groups. The menu named
// "yasomi-groups" only emits an event (method "skip"): choosing a group
// selects the observations of its units, in the other views and on the map
// itself, and "no group" clears the selection. The menu follows the
// selection made in any view: it shows the group whose observations are
// exactly those selected, or "no group". A selection is cleared by
// null, as the figures of plotly do (crosstalk's clear() sends undefined,
// which they reject). With the slider of the partitions of super-clusters
// (see plotly-partitions.js), the trace also carries the unit of each
// observation in meta.units, and the menu lists the groups of the partition
// chosen, given by the argument of the step of the slider. This function is
// called by htmlwidgets::onRender() when the figure is drawn.
function(el, x) {
  if (el.yasomiGroups) {
    return;
  }
  el.yasomiGroups = true;
  var linked = null;
  for (var i = 0; i < x.data.length; i++) {
    var meta = x.data[i].meta;
    if (x.data[i].set && meta && meta.groups) {
      linked = x.data[i];
    }
  }
  if (linked === null) {
    return;
  }
  // the keys of the observations of each group
  var keys = {};
  var setGroups = function(groupOf) {
    keys = {};
    for (var i = 0; i < linked.key.length; i++) {
      var group = groupOf(i);
      if (group !== null && group !== undefined) {
        (keys[group] = keys[group] || []).push(String(linked.key[i]));
      }
    }
  };
  setGroups(function(i) { return linked.meta.groups[i]; });
  var selection = new crosstalk.SelectionHandle(linked.set);
  el.on("plotly_buttonclicked", function(event) {
    if (!event.menu || event.menu.name !== "yasomi-groups") {
      return;
    }
    var group = event.button.args[0];
    selection.set(group === null || group === undefined ? null : keys[group]);
  });
  var sameKeys = function(a, b) {
    if (a.length !== b.length) {
      return false;
    }
    var seen = {};
    a.forEach(function(key) { seen[key] = true; });
    return b.every(function(key) { return seen[String(key)]; });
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
      Plotly.relayout(el, update);
    }
  };
  selection.on("change", function(event) {
    follow(event.value || []);
  });
  el.on("plotly_sliderchange", function(event) {
    if (!event.slider || event.slider.name !== "yasomi-partitions" ||
        !linked.meta.units) {
      return;
    }
    var state = event.step.args[0];
    setGroups(function(i) {
      var unit = linked.meta.units[i];
      return unit === null ? null : state.labels[unit - 1];
    });
    var buttons = [{method: "skip", label: "no group", args: [null]}];
    state.groups.forEach(function(group) {
      buttons.push({method: "skip", label: "group " + group, args: [group]});
    });
    var update = {};
    (el.layout.updatemenus || []).forEach(function(menu, m) {
      if (menu.name === "yasomi-groups") {
        update["updatemenus[" + m + "].buttons"] = buttons;
        update["updatemenus[" + m + "].active"] = 0;
      }
    });
    Plotly.relayout(el, update).then(function() {
      follow(selection.value || []);
    });
  });
}
