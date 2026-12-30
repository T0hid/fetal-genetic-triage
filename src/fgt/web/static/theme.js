/* Theme: "light" (the default, as in GSP Severity Studio), "dark", or "system" (follows the OS).
   Loaded before CSS so the page never flashes the wrong theme. The choice is kept in this browser only. */
(function () {
  "use strict";
  var KEY = "fgt-theme", root = document.documentElement;
  function read() { try { return localStorage.getItem(KEY) || "light"; } catch (e) { return "light"; } }
  function apply(v) {
    if (v !== "system" && v !== "dark") v = "light";
    root.setAttribute("data-theme", v);
    var btns = document.querySelectorAll("[data-theme-set]");
    for (var i = 0; i < btns.length; i++) btns[i].setAttribute("aria-checked", String(btns[i].getAttribute("data-theme-set") === v));
  }
  apply(read());
  document.addEventListener("DOMContentLoaded", function () {
    apply(read());
    var btns = document.querySelectorAll("[data-theme-set]");
    for (var i = 0; i < btns.length; i++) {
      btns[i].addEventListener("click", function (e) {
        var v = e.currentTarget.getAttribute("data-theme-set");
        try { localStorage.setItem(KEY, v); } catch (err) { /* private mode: still apply */ }
        apply(v);
      });
    }
  });
})();
