(function () {
  "use strict";
  var MAX_LINES = 20000;
  function box() { return document.getElementById("xs-live-console"); }
  function updateCount() {
    var el = box(), count = document.querySelector(".vstdavis-console-count");
    if (el && count) count.textContent = el.childElementCount.toLocaleString() + " lines";
  }
  function follow() {
    var el = box(), auto = document.getElementById("console_autoscroll");
    if (el && (!auto || auto.checked)) el.scrollTop = el.scrollHeight;
  }
  function append(message) {
    var el = box(); if (!el || !message || !message.entries) return;
    var nearBottom = el.clientHeight === 0 || el.scrollHeight-el.scrollTop-el.clientHeight < 40;
    var fragment = document.createDocumentFragment();
    message.entries.forEach(function(entry) {
      var line = document.createElement("div");
      var kind = /^(cmd|out|message|warning|error|success|click|nav|event|info)$/.test(entry.t) ? entry.t : "out";
      line.className = "cl cl-" + kind;
      line.textContent = String(entry.x || ""); fragment.appendChild(line);
    });
    el.appendChild(fragment);
    while (el.childElementCount > MAX_LINES) el.removeChild(el.firstChild);
    updateCount(); if (nearBottom) follow();
  }
  function register() {
    if (!window.Shiny || !Shiny.addCustomMessageHandler) return false;
    Shiny.addCustomMessageHandler("xs-console-append", append); return true;
  }
  if (!register()) { var timer = window.setInterval(function(){ if(register())window.clearInterval(timer); },100); }
  document.addEventListener("change", function(event) {
    var el=box(); if(!el)return;
    if(event.target.id === "console_wrap") el.classList.toggle("nowrap",!event.target.checked);
    if(event.target.id === "console_filter") {
      el.classList.remove("filter-actions","filter-commands","filter-issues");
      if(["actions","commands","issues"].indexOf(event.target.value)>=0) el.classList.add("filter-"+event.target.value);
    }
    if(["console_filter","console_autoscroll"].indexOf(event.target.id)>=0) follow();
  });
  document.addEventListener("click", function(event) {
    var button = event.target.closest ? event.target.closest("button.action-button") : null;
    if (!button || button.disabled) return;
    if (button.id === "console_clear") { var el=box(); if(el)el.textContent="";updateCount(); }
    if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue("xs_console_click", {
      id:button.id,label:button.textContent.trim().replace(/\s+/g," "),nonce:Date.now()
    },{priority:"event"});
  }, true);
  if (window.jQuery) window.jQuery(document).on("shown.bs.tab",follow);
})();
