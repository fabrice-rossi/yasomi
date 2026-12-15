// Slider of the partitions of the figures of som_plotly() for super-clusters
// with several numbers of super-clusters. The traces of each partition (the
// borders, the cells coloured by super-cluster) are marked by the index of
// their partition, from 0, in meta.partition. The slider named
// "yasomi-partitions" only emits an event (method "skip"); the argument of
// each step gives the index of its partition and the group of each unit in
// labels. Choosing a step shows the traces of its partition, hides the
// others and writes the group of each unit in the tooltips: in those of the
// traces and in those that the menus (the component planes) restyle. The
// group follows ", group " in the line below the title of a tooltip,
// "<b>Unit i</b>"; the tooltips of the cells between the units have no
// title. The menu of the groups follows the partition by itself (see
// plotly-groups.js). This function is called by htmlwidgets::onRender() when
// the figure is drawn.
function(el, x) {
  if (el.yasomiPartitions) {
    return;
  }
  el.yasomiPartitions = true;
  var title = /^<b>Unit (\d+)<\/b><br>/;
  var withGroup = function(text, labels) {
    var unit = typeof text === "string" ? title.exec(text) : null;
    if (unit === null) {
      return text;
    }
    // the group is in the line below the title, after the number of
    // observations: the names of the observations come after it
    var line = unit[0].length;
    var end = text.indexOf("<br>", line);
    if (end < 0) {
      end = text.length;
    }
    var start = text.slice(line, end).indexOf(", group ");
    if (start < 0) {
      return text;
    }
    start += line + ", group ".length;
    return text.slice(0, start) + labels[Number(unit[1]) - 1] +
      text.slice(end);
  };
  var withGroups = function(texts, labels) {
    if (!Array.isArray(texts)) {
      return withGroup(texts, labels);
    }
    return texts.map(function(text) { return withGroups(text, labels); });
  };
  el.on("plotly_sliderchange", function(event) {
    if (!event.slider || event.slider.name !== "yasomi-partitions") {
      return;
    }
    var state = event.step.args[0];
    var marked = [];
    var visible = [];
    var tipped = [];
    var texts = [];
    el.data.forEach(function(trace, i) {
      if (trace.meta && trace.meta.partition !== undefined) {
        marked.push(i);
        visible.push(trace.meta.partition === state.partition);
      }
      if (trace.hovertext !== undefined) {
        tipped.push(i);
        texts.push(withGroups(trace.hovertext, state.labels));
      }
    });
    var menus = {};
    (el.layout.updatemenus || []).forEach(function(menu, m) {
      (menu.buttons || []).forEach(function(button, b) {
        var restyle = button.args && button.args[0];
        if (restyle && restyle.hovertext !== undefined) {
          var args = button.args.slice();
          args[0] = Object.assign({}, restyle, {
            hovertext: withGroups(restyle.hovertext, state.labels)
          });
          menus["updatemenus[" + m + "].buttons[" + b + "].args"] = args;
        }
      });
    });
    if (marked.length > 0) {
      Plotly.restyle(el, {visible: visible}, marked);
    }
    if (tipped.length > 0) {
      Plotly.restyle(el, {hovertext: texts}, tipped);
    }
    if (Object.keys(menus).length > 0) {
      Plotly.relayout(el, menus);
    }
  });
}
