// Editor of the groups of the units of the figures of som_plotly(edit_groups
// = TRUE). Three traces of the figure, marked by meta.editor, draw the
// groups: "borders", the borders between the groups, with every side between
// neighbouring units in its meta (units from and to, from 1, and the ends of
// the side); "groups", a marker of the colour of its group at each unit; and
// "units", rings shown around the units selected, whose meta holds the groups
// the editor starts from: the group of each unit in labels (null for none),
// their names in groups, their colours in colours, the colours of new groups
// in palette, and insert, whether the tooltips give the groups.
//
// A panel on the left of the map lists the groups, each with a box to check
// it, its colour and its name, which can be changed, and its number of units.
// Its buttons make a new group of the units selected (by a box or a lasso,
// or by taps with a finger: the event yasomi_unit_tap of plotly-touch.js),
// add them to the group checked, remove them from their groups, merge the
// groups checked into the first one, delete the groups checked, and go back
// to the groups the editor started from, or to the partition of the slider
// of the super-clusters, which also resets the groups when it moves. The
// groups are exported as R code, a vector of the group of each unit (NA for
// none) copied to the clipboard, or as a CSV file. Each change redraws the
// borders and the markers, and calls the script of the groups
// (plotly-groups.js), which writes the groups in the tooltips and in the menu
// of the groups. el.yasomiEditor gives the state of the editor and its
// actions, for checks, and dock(), which moves the panel below the figure. This function is called by htmlwidgets::onRender()
// when the figure is drawn.
function(el, x) {
  if (el.yasomiEditor) {
    return;
  }
  var traces = {};
  x.data.forEach(function(trace, i) {
    if (trace.meta && trace.meta.editor) {
      traces[trace.meta.editor] = i;
    }
  });
  if (traces.units === undefined) {
    return;
  }
  var setup = x.data[traces.units].meta;
  var sides = x.data[traces.borders].meta;
  var asArray = function(value) {
    if (value === null || value === undefined) {
      return [];
    }
    return Array.isArray(value) ? value.slice() : [value];
  };
  var palette = asArray(setup.palette);
  var insert = setup.insert === true;
  // the state of the editor: the group of each unit, the names of the
  // groups in order, their colours and the groups checked; base, the
  // groups it starts from, as the figure or the slider gives them
  var state = {};
  var base = setup;
  var checked = {};
  var copyState = function(source) {
    var colours = {};
    var groups = asArray(source.groups).map(String);
    var given = asArray(source.colours);
    groups.forEach(function(group, g) {
      colours[group] = given[g] || palette[g % palette.length];
    });
    return {
      labels: asArray(source.labels).map(function(label) {
        return label === null || label === undefined ? null : String(label);
      }),
      groups: groups,
      colours: colours
    };
  };
  var counts = function() {
    var count = {};
    state.labels.forEach(function(label) {
      if (label !== null) {
        count[label] = (count[label] || 0) + 1;
      }
    });
    return count;
  };

  // the panel
  if (window.getComputedStyle(el).position === "static") {
    el.style.position = "relative";
  }
  var make = function(tag, style, text) {
    var node = document.createElement(tag);
    if (style) {
      node.style.cssText = style;
    }
    if (text !== undefined) {
      node.textContent = text;
    }
    return node;
  };
  var panel = make("div",
    "position: absolute; left: 4px; top: 4px; width: 190px; z-index: 1001;" +
    "box-sizing: border-box; padding: 6px; background: #ffffff;" +
    "border: 1px solid #d0d0d0; border-radius: 4px;" +
    "font: 12px sans-serif; color: #333333; overflow-y: auto;");
  panel.className = "yasomi-editor";
  var header = make("div",
    "display: flex; justify-content: space-between; align-items: center;" +
    "font-weight: bold; margin-bottom: 4px;");
  header.appendChild(make("span", "", "Groups"));
  var toggle = make("button",
    "border: none; background: none; cursor: pointer; font-size: 14px;" +
    "padding: 0 2px;", "−");
  toggle.title = "Hide or show the editor";
  header.appendChild(toggle);
  panel.appendChild(header);
  var body = make("div");
  panel.appendChild(body);
  toggle.addEventListener("click", function() {
    var hidden = body.style.display === "none";
    body.style.display = hidden ? "" : "none";
    toggle.textContent = hidden ? "−" : "+";
  });
  // larger buttons for a finger (#147)
  var coarse = typeof window.matchMedia === "function" &&
    window.matchMedia("(pointer: coarse)").matches;
  var buttonStyle = (coarse ?
    "font: 14px sans-serif; padding: 6px 8px; min-height: 40px;" :
    "font: 11px sans-serif; padding: 2px 4px;") +
    "margin: 1px; cursor: pointer;";
  var row = function(parent) {
    var div = make("div",
      "display: flex; flex-wrap: wrap; gap: 2px; margin: 3px 0;");
    parent.appendChild(div);
    return div;
  };
  var buttons = {};
  var addButton = function(parent, name, label, title, action) {
    var button = make("button", buttonStyle, label);
    button.title = title;
    button.className = "yasomi-editor-" + name;
    button.addEventListener("click", action);
    parent.appendChild(button);
    buttons[name] = button;
  };
  var selected = make("div", "color: #666666;");
  body.appendChild(selected);
  var actions = row(body);
  var list = make("div",
    "margin: 4px 0; border-top: 1px solid #e0e0e0;" +
    "border-bottom: 1px solid #e0e0e0; padding: 2px 0;");
  body.appendChild(list);
  var changes = row(body);
  var exports = row(body);
  var status = make("div", "color: #a03030; min-height: 1em;");
  body.appendChild(status);
  var output = make("textarea",
    "display: none; width: 100%; box-sizing: border-box; height: 5em;" +
    "font: 10px monospace;");
  output.readOnly = true;
  body.appendChild(output);
  el.appendChild(panel);
  // the panel lies over the left margin of the figure or, docked, below
  // the figure (on narrow touch screens, by plotly-touch.js)
  var docked = false;
  var fit = function() {
    panel.style.maxHeight = docked ? "none" :
      Math.max(el.clientHeight - 8, 100) + "px";
  };
  var dock = function(below) {
    if (below === docked) {
      return;
    }
    docked = below;
    panel.style.position = below ? "static" : "absolute";
    panel.style.width = below ? "auto" : "190px";
    if (below) {
      el.parentNode.insertBefore(panel, el.nextSibling);
    } else {
      el.appendChild(panel);
    }
    fit();
  };
  fit();
  el.on("plotly_relayout", fit);

  // the units selected, from the rings of the units
  var selection = function() {
    var points = el.data[traces.units].selectedpoints;
    return asArray(points).map(Number).sort(function(a, b) {
      return a - b;
    });
  };
  var showSelection = function() {
    var units = selection().length;
    selected.textContent = units === 0 ? "No unit selected" :
      units + (units === 1 ? " unit selected" : " units selected");
  };
  el.on("plotly_selected", showSelection);
  // plotly.js unselects the units before a deselection, except after a
  // double tap (plotly-touch.js), which unselects the units tapped
  el.on("plotly_deselect", function() {
    if (selection().length === 0) {
      showSelection();
      return;
    }
    setTimeout(function() {
      Plotly.restyle(el, {selectedpoints: [null]}, [traces.units])
        .then(showSelection);
    }, 0);
  });
  // a tap on a unit with a finger (plotly-touch.js) selects it, or
  // unselects it. The tap then selects the observations of the unit: when
  // plotly::highlight() starts to dim the other ones, it unselects the
  // points of every trace, hence the selection set afterwards
  el.on("yasomi_unit_tap", function(event) {
    var units = selection();
    var index = event.unit - 1;
    var at = units.indexOf(index);
    if (at >= 0) {
      units.splice(at, 1);
    } else {
      units.push(index);
    }
    setTimeout(function() {
      Plotly.restyle(el, {
        selectedpoints: [units.length > 0 ? units : null]
      }, [traces.units]).then(showSelection);
    }, 0);
  });
  var say = function(message) {
    status.textContent = message || "";
  };

  // the drawing of the groups
  var draw = function() {
    var labels = state.labels;
    var xs = [];
    var ys = [];
    for (var j = 0; j < sides.from.length; j++) {
      var a = labels[sides.from[j] - 1];
      var b = labels[sides.to[j] - 1];
      var shown = a === null || b === null ? (a === null) !== (b === null) :
        a !== b;
      if (shown) {
        xs.push(sides.x[j], sides.xend[j], null);
        ys.push(sides.y[j], sides.yend[j], null);
      }
    }
    var none = "rgba(0, 0, 0, 0)";
    var colours = labels.map(function(label) {
      return label === null ? none : state.colours[label];
    });
    var lines = labels.map(function(label) {
      return label === null ? none : "#ffffff";
    });
    var done = [
      // drawn from the layout of the figure, then moved with a rotated map
      Plotly.restyle(el, {x: [xs], y: [ys]}, [traces.borders]).then(
        function() {
          if (el.yasomiRotation) {
            el.yasomiRotation.rebase(traces.borders);
          }
        }
      ),
      Plotly.restyle(el, {
        "marker.color": [colours], "marker.line.color": [lines]
      }, [traces.groups])
    ];
    if (el.yasomiGroups) {
      done.push(el.yasomiGroups.set(labels, state.groups, insert));
    }
    showList();
    return Promise.all(done);
  };
  var showList = function() {
    while (list.firstChild) {
      list.removeChild(list.firstChild);
    }
    var count = counts();
    if (state.groups.length === 0) {
      list.appendChild(make("div", "color: #666666;", "No group"));
    }
    state.groups.forEach(function(group) {
      var item = make("div",
        "display: flex; align-items: center; gap: 3px; margin: 1px 0;");
      item.className = "yasomi-editor-group";
      var box = make("input", "margin: 0;");
      box.type = "checkbox";
      box.checked = checked[group] === true;
      box.title = "Check the group";
      box.addEventListener("change", function() {
        if (box.checked) {
          checked[group] = true;
        } else {
          delete checked[group];
        }
      });
      var colour = make("input",
        "width: 20px; height: 18px; padding: 0; border: none;" +
        "background: none;");
      colour.type = "color";
      colour.value = state.colours[group];
      colour.title = "Change the colour of the group";
      colour.addEventListener("change", function() {
        state.colours[group] = colour.value;
        draw();
      });
      var name = make("input", "width: 0; flex: 1; font: 11px sans-serif;");
      name.type = "text";
      name.value = group;
      name.title = "Rename the group";
      name.addEventListener("change", function() {
        rename(group, name.value.trim());
      });
      var size = make("span", "color: #666666; min-width: 2em;" +
        "text-align: right;", String(count[group] || 0));
      size.title = "Number of units";
      item.appendChild(box);
      item.appendChild(colour);
      item.appendChild(name);
      item.appendChild(size);
      list.appendChild(item);
    });
  };

  // the changes of the groups
  var prune = function() {
    var count = counts();
    state.groups = state.groups.filter(function(group) {
      if (count[group]) {
        return true;
      }
      delete state.colours[group];
      delete checked[group];
      return false;
    });
  };
  var change = function() {
    prune();
    say("");
    output.style.display = "none";
    return draw();
  };
  var newName = function() {
    var used = {};
    state.groups.forEach(function(group) { used[group] = true; });
    var n = 1;
    while (used[String(n)]) {
      n++;
    }
    return String(n);
  };
  var newColour = function() {
    var used = {};
    state.groups.forEach(function(group) {
      used[state.colours[group].toLowerCase()] = true;
    });
    for (var c = 0; c < palette.length; c++) {
      if (!used[palette[c].toLowerCase()]) {
        return palette[c];
      }
    }
    return palette[state.groups.length % palette.length];
  };
  var checkedGroups = function() {
    return state.groups.filter(function(group) {
      return checked[group] === true;
    });
  };
  var needSelection = function() {
    var units = selection();
    if (units.length === 0) {
      say("Select units first, with the box or the lasso.");
    }
    return units;
  };
  var editor = {
    newGroup: function() {
      var units = needSelection();
      if (units.length === 0) {
        return;
      }
      var group = newName();
      state.colours[group] = newColour();
      state.groups.push(group);
      units.forEach(function(unit) { state.labels[unit] = group; });
      return change();
    },
    addTo: function() {
      var target = checkedGroups();
      if (target.length !== 1) {
        say("Check the group to add the units to.");
        return;
      }
      var units = needSelection();
      if (units.length === 0) {
        return;
      }
      units.forEach(function(unit) { state.labels[unit] = target[0]; });
      return change();
    },
    remove: function() {
      var units = needSelection();
      if (units.length === 0) {
        return;
      }
      units.forEach(function(unit) { state.labels[unit] = null; });
      return change();
    },
    merge: function() {
      var merged = checkedGroups();
      if (merged.length < 2) {
        say("Check the groups to merge.");
        return;
      }
      state.labels = state.labels.map(function(label) {
        return label !== null && checked[label] ? merged[0] : label;
      });
      checked = {};
      checked[merged[0]] = true;
      return change();
    },
    deleteGroups: function() {
      var deleted = checkedGroups();
      if (deleted.length === 0) {
        say("Check the groups to delete.");
        return;
      }
      state.labels = state.labels.map(function(label) {
        return label !== null && checked[label] ? null : label;
      });
      return change();
    },
    reset: function() {
      state = copyState(base);
      checked = {};
      return change();
    },
    code: function() {
      var numbers = state.groups.every(function(group) {
        return /^[0-9]+$/.test(group);
      });
      var values = state.labels.map(function(label) {
        if (label === null) {
          return "NA";
        }
        return numbers ? label : JSON.stringify(label);
      });
      return "c(" + values.join(", ") + ")";
    },
    csv: function() {
      var lines = ["unit,group"];
      state.labels.forEach(function(label, i) {
        var value = label === null ? "" : label;
        if (/[",\n]/.test(value)) {
          value = "\"" + value.replace(/"/g, "\"\"") + "\"";
        }
        lines.push((i + 1) + "," + value);
      });
      return lines.join("\n") + "\n";
    },
    state: function() {
      return {
        labels: state.labels.slice(), groups: state.groups.slice(),
        colours: state.groups.map(function(group) {
          return state.colours[group];
        }),
        checked: checkedGroups()
      };
    },
    check: function(groups) {
      checked = {};
      groups.forEach(function(group) { checked[String(group)] = true; });
      showList();
    }
  };
  var rename = function(group, name) {
    if (name === group) {
      return;
    }
    if (name === "" || state.groups.indexOf(name) >= 0) {
      say(name === "" ? "A group needs a name." :
        "Another group is named " + name + ".");
      showList();
      return;
    }
    state.groups[state.groups.indexOf(group)] = name;
    state.colours[name] = state.colours[group];
    delete state.colours[group];
    if (checked[group]) {
      checked[name] = true;
      delete checked[group];
    }
    state.labels = state.labels.map(function(label) {
      return label === group ? name : label;
    });
    return change();
  };
  editor.rename = rename;

  addButton(actions, "new", "New group",
    "Make a new group of the units selected", editor.newGroup);
  addButton(actions, "add", "Add to",
    "Add the units selected to the group checked", editor.addTo);
  addButton(actions, "remove", "Remove",
    "Remove the units selected from their groups", editor.remove);
  addButton(changes, "merge", "Merge",
    "Merge the groups checked into the first one", editor.merge);
  addButton(changes, "delete", "Delete",
    "Delete the groups checked: their units have no group",
    editor.deleteGroups);
  addButton(changes, "reset", "Reset",
    "Go back to the groups the editor started from", editor.reset);
  addButton(exports, "copy", "Copy R code",
    "Copy the group of each unit as R code", function() {
      var code = editor.code();
      var show = function() {
        output.value = code;
        output.style.display = "";
        output.select();
        say("Copy the code below.");
      };
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(code).then(function() {
          output.style.display = "none";
          say("");
          status.style.color = "#307030";
          status.textContent = "Copied to the clipboard.";
          setTimeout(function() {
            status.style.color = "#a03030";
            say("");
          }, 2000);
        }, show);
      } else {
        show();
      }
    });
  addButton(exports, "csv", "CSV",
    "Download the group of each unit as a CSV file", function() {
      var blob = new Blob([editor.csv()], {type: "text/csv"});
      var link = document.createElement("a");
      link.href = URL.createObjectURL(blob);
      link.download = "groups.csv";
      document.body.appendChild(link);
      link.click();
      document.body.removeChild(link);
      setTimeout(function() { URL.revokeObjectURL(link.href); }, 1000);
    });

  // the slider of the super-clusters starts the groups again from its
  // partition
  el.on("plotly_sliderchange", function(event) {
    if (!event.slider || event.slider.name !== "yasomi-partitions") {
      return;
    }
    base = event.step.args[0];
    editor.reset();
  });

  state = copyState(base);
  editor.dock = dock;
  el.yasomiEditor = editor;
  showSelection();
  showList();
}
