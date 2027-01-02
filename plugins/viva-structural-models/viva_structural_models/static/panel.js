// Structural models — pick any structural packing in the workspace and view it in the
// vendored parsimony viewer. Page-mode panel: owns the main content area.
//   ctx.el    page body to render into
//   ctx.base  "/plugins/structural-models/"   (static asset base)
//   ctx.api(path) -> Promise<json>            (fetch under the plugin API)
window.StructuralModelsPanel = function (ctx) {
  var el = ctx.el;
  el.innerHTML =
    '<div class="sm-wrap">' +
    '  <div class="sm-side">' +
    '    <div class="sm-head">Structural models</div>' +
    '    <div class="sm-sub">Each study that produced a parsimony packing. Select one to view it in 3D.</div>' +
    '    <div id="sm-list" class="sm-list">Loading…</div>' +
    '    <div id="sm-pending" class="sm-pending"></div>' +
    '  </div>' +
    '  <div class="sm-main">' +
    '    <div id="sm-bar" class="sm-bar"></div>' +
    '    <iframe id="sm-viewer" class="sm-viewer" title="parsimony viewer"></iframe>' +
    '    <div id="sm-empty" class="sm-empty">Select a model on the left to load it in the parsimony viewer.</div>' +
    '  </div>' +
    '</div>';

  var listEl = el.querySelector('#sm-list');
  var pendEl = el.querySelector('#sm-pending');
  var barEl = el.querySelector('#sm-bar');
  var frame = el.querySelector('#sm-viewer');
  var empty = el.querySelector('#sm-empty');
  var viewerBase = ctx.base + 'viewer/index.html';

  function fmt(n) { return (n || 0).toLocaleString(); }

  function load(model) {
    el.querySelectorAll('.sm-item').forEach(function (n) {
      n.classList.toggle('active', n.getAttribute('data-study') === model.study);
    });
    if (!model.available) {
      empty.style.display = 'flex';
      frame.style.display = 'none';
      empty.textContent = 'This model has no streamable pack yet' +
        (model.hosted ? '' : ' (local-only — publish it to a viewer URL to stream it here).');
      barEl.innerHTML = '';
      return;
    }
    empty.style.display = 'none';
    frame.style.display = 'block';
    frame.src = viewerBase + '?file=' + encodeURIComponent(model.pack_url);
    var s = model.summary || {};
    barEl.innerHTML =
      '<span class="sm-title">' + (model.title || model.study) + '</span>' +
      '<span class="sm-tag">' + model.state + '</span>' +
      (s.total_instances ? '<span class="sm-meta">' + fmt(s.total_instances) + ' instances · ' +
        fmt(s.n_ingredients) + ' species</span>' : '') +
      '<a class="sm-pop" target="_blank" rel="noopener" href="' + frame.src + '">open full screen ↗</a>';
  }

  ctx.api('/models').then(function (d) {
    var models = (d && d.models) || [];
    if (!models.length) {
      listEl.innerHTML = '<div class="sm-none">No structural packings found in this workspace.</div>';
    } else {
      listEl.innerHTML = '';
      models.forEach(function (m) {
        var s = m.summary || {};
        var item = document.createElement('button');
        item.className = 'sm-item' + (m.available ? '' : ' disabled');
        item.setAttribute('data-study', m.study);
        item.innerHTML =
          '<div class="sm-item-title">' + (m.title || m.study) + '</div>' +
          '<div class="sm-item-sub">' + m.state +
          (s.total_instances ? ' · ' + fmt(s.total_instances) + ' instances' : '') +
          (m.available ? '' : ' · pack not hosted') + '</div>';
        item.addEventListener('click', function () { load(m); });
        listEl.appendChild(item);
      });
      var first = models.filter(function (m) { return m.available; })[0];
      if (first) load(first);
    }
    var pend = (d && d.pending) || [];
    if (pend.length) {
      pendEl.innerHTML = '<div class="sm-pend-head">Pending</div>' +
        pend.map(function (p) {
          return '<div class="sm-pend"><b>' + p.slug + '</b><span>' + p.note + '</span></div>';
        }).join('');
    }
  }).catch(function (e) {
    listEl.innerHTML = '<div class="sm-none">Could not load models: ' + e + '</div>';
  });
};
