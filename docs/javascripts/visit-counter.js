/* 轻量访问统计：只请求不蒜子的汇总数据，不加载其远程脚本。
 * 仅显示站点访客数与浏览次数，不记录页面路径；本地预览不计数。 */
(function () {
  "use strict";

  if (
    location.protocol === "file:" ||
    location.hostname === "localhost" ||
    location.hostname === "127.0.0.1"
  ) {
    return;
  }

  var callbackName = "busuanziCallback_" + Math.random().toString(36).slice(2);
  var script = document.createElement("script");
  var timer;
  var finished = false;

  function cleanup() {
    if (timer) clearTimeout(timer);
    if (script && script.parentNode) script.parentNode.removeChild(script);
    try {
      delete window[callbackName];
    } catch (e) {
      window[callbackName] = undefined;
    }
  }

  window[callbackName] = function (data) {
    if (finished) return;
    finished = true;
    cleanup();

    var uv = document.getElementById("busuanzi_value_site_uv");
    var pv = document.getElementById("busuanzi_value_site_pv");
    var box = document.getElementById("busuanzi_container_site_uv");

    if (uv && data && data.site_uv != null) uv.textContent = data.site_uv;
    if (pv && data && data.site_pv != null) pv.textContent = data.site_pv;
    if (box && uv && uv.textContent !== "") box.style.display = "inline";
  };

  script.async = true;
  script.referrerPolicy = "origin";
  script.src =
    "https://busuanzi.ibruce.info/busuanzi?jsonpCallback=" +
    encodeURIComponent(callbackName);
  script.onerror = cleanup;
  document.head.appendChild(script);

  timer = setTimeout(function () {
    if (!finished) {
      finished = true;
      cleanup();
    }
  }, 4000);
})();
