// Slider of the partitions of the figures of som_plotly() for super-clusters
// with several numbers of super-clusters. The traces of each partition (the
// borders, the cells coloured by super-cluster) are marked by the index of
// their partition, from 0, in meta.partition. The slider named
// "yasomi-partitions" only emits an event (method "skip"); the argument of
// each step gives the index of its partition, the group of each unit in
// labels and the groups in groups. Choosing a step shows the traces of its
// partition and hides the others; the script of the groups
// (plotly-groups.js) writes the groups of the units in the tooltips and in
// the menu of the groups. This function is called by
// htmlwidgets::onRender() when the figure is drawn.
function(el, x) {
  if (el.yasomiPartitions) {
    return;
  }
  el.yasomiPartitions = true;
  el.on("plotly_sliderchange", function(event) {
    if (!event.slider || event.slider.name !== "yasomi-partitions") {
      return;
    }
    var state = event.step.args[0];
    var marked = [];
    var visible = [];
    el.data.forEach(function(trace, i) {
      if (trace.meta && trace.meta.partition !== undefined) {
        marked.push(i);
        visible.push(trace.meta.partition === state.partition);
      }
    });
    if (marked.length > 0) {
      Plotly.restyle(el, {visible: visible}, marked);
    }
    if (el.yasomiGroups) {
      el.yasomiGroups.set(state.labels, state.groups, false);
    }
  });
}
