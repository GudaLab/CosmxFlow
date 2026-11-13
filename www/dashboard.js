(function () {
  "use strict";
  function syncBoxes() {
    document.querySelectorAll('.box-header [data-widget="collapse"]').forEach(function (b) {
      var box = b.closest('.box'), collapsed = box.classList.contains('collapsed-box');
      b.setAttribute('aria-expanded', String(!collapsed));
      b.setAttribute('title', collapsed ? 'Show panel' : 'Hide panel');
      b.setAttribute('aria-label', collapsed ? 'Expand panel' : 'Collapse panel');
      var label = b.querySelector('.csmi-toggle-label');
      if (label) label.remove();
    });
  }
  function start() {
    syncBoxes();
    new MutationObserver(function () { syncBoxes(); }).observe(document.body, {childList:true, subtree:true, attributes:true, attributeFilter:['class']});
    if (window.jQuery) window.jQuery(document).on('shiny:value', function (e) {
      if (e.name === 'console_text') window.setTimeout(function () {
        var box = document.getElementById('xs-live-console'), auto = document.getElementById('console_autoscroll');
        if (box && auto && auto.checked) box.scrollTop = box.scrollHeight;
      }, 0);
    });
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', start); else start();
})();
