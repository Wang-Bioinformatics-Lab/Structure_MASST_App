// "Save SVG" and "Save PNG" on a DomainMASST tree page (microbe_masst's
// collapsible tree). The StructureMASST app adds this script to each tree page
// it saves (src/workflows.rs, add_tree_exports). Both save the whole tree as it
// is expanded now, whatever part of it is on screen, with the page's styles
// written into the drawing so it looks the same on its own.
(function () {
  var menu = document.getElementById('firstMenu');
  if (!menu || !document.querySelector('#tree-container svg')) return;

  // what the page's style sheet gives the tree's lines, circles, pies and labels
  var PROPS = ['fill', 'fill-opacity', 'stroke', 'stroke-width', 'stroke-opacity', 'stroke-dasharray',
               'opacity', 'font-family', 'font-size', 'font-weight', 'font-style', 'text-anchor',
               'dominant-baseline'];

  // the page's file name without "topic_masst_": <query>_<tree>
  function stem() {
    var f = decodeURIComponent(location.pathname.split('/').pop() || '').replace(/\.html?$/i, '');
    f = f.replace(/^topic_masst_+/, '').replace(/[^A-Za-z0-9._-]+/g, '_');
    return 'domainmasst_' + (f || 'tree');
  }

  // the tree as a stand-alone SVG: { text, w, h }
  function drawing() {
    var src = document.querySelector('#tree-container svg');
    var group = src && src.querySelector('g');
    if (!group) return null;
    var box = group.getBBox(), pad = 20;
    var w = Math.ceil(box.width + 2 * pad), h = Math.ceil(box.height + 2 * pad);
    var out = src.cloneNode(true);
    var from = src.querySelectorAll('*'), to = out.querySelectorAll('*');
    for (var i = 0; i < from.length; i++) {
      var cs = getComputedStyle(from[i]);
      if (cs.display === 'none' || cs.visibility === 'hidden') {
        if (to[i].parentNode) to[i].parentNode.removeChild(to[i]);
        continue;
      }
      var style = [];
      for (var j = 0; j < PROPS.length; j++) {
        var v = cs.getPropertyValue(PROPS[j]);
        if (v) style.push(PROPS[j] + ':' + v);
      }
      to[i].setAttribute('style', style.join(';'));
      to[i].removeAttribute('class');
    }
    // the whole tree, not the part panned and zoomed to
    out.querySelector('g').setAttribute('transform', 'translate(' + (pad - box.x) + ',' + (pad - box.y) + ')');
    out.removeAttribute('class');
    out.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
    out.setAttribute('width', w);
    out.setAttribute('height', h);
    out.setAttribute('viewBox', '0 0 ' + w + ' ' + h);
    var bg = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
    bg.setAttribute('width', w);
    bg.setAttribute('height', h);
    bg.setAttribute('fill', 'white');
    out.insertBefore(bg, out.firstChild);
    var text = '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(out);
    return { text: text, w: w, h: h };
  }

  function save(name, blob) {
    var a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = name;
    document.body.appendChild(a);
    a.click();
    a.parentNode.removeChild(a);
    setTimeout(function () { URL.revokeObjectURL(a.href); }, 30000);
  }

  function failed(btn, label) {
    btn.disabled = false;
    btn.value = label + ' failed';
    setTimeout(function () { btn.value = label; }, 4000);
  }

  function saveSvg(btn) {
    var d = drawing();
    if (!d) return failed(btn, btn.value);
    save(stem() + '.svg', new Blob([d.text], { type: 'image/svg+xml' }));
  }

  // the drawing on a canvas: three times its size, or less where a browser could
  // not hold the image (16384 pixels a side, 40 million pixels)
  function savePng(btn) {
    var label = btn.value, d = drawing();
    if (!d) return failed(btn, label);
    var k = Math.max(0.1, Math.min(3, 16384 / Math.max(d.w, d.h), Math.sqrt(4e7 / (d.w * d.h))));
    btn.disabled = true;
    var img = new Image();
    img.onload = function () {
      try {
        var cv = document.createElement('canvas');
        cv.width = Math.round(d.w * k);
        cv.height = Math.round(d.h * k);
        cv.getContext('2d').drawImage(img, 0, 0, cv.width, cv.height);
        cv.toBlob(function (b) {
          if (!b) return failed(btn, label);
          save(stem() + '.png', b);
          btn.disabled = false;
        }, 'image/png');
      } catch (e) { failed(btn, label); }
    };
    img.onerror = function () { failed(btn, label); };
    img.src = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(d.text);
  }

  function button(label, title, run) {
    var b = document.createElement('input');
    b.type = 'button';
    b.value = label;
    b.title = title;
    b.addEventListener('click', function () { run(b); });
    return b;
  }
  menu.appendChild(document.createTextNode(' '));
  menu.appendChild(button('Save SVG', 'The whole tree as expanded now, as an SVG drawing (for editing; sharp at any size)', saveSvg));
  menu.appendChild(document.createTextNode(' '));
  menu.appendChild(button('Save PNG', 'The whole tree as expanded now, as a PNG image', savePng));
})();
