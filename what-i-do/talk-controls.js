(() => {
  const talkControls = document.getElementById("talk-controls");
  const fullscreenButton = talkControls.querySelector("button");
  const fullscreenStatus = talkControls.querySelector('[role="status"]');
  const root = document.documentElement;

  talkControls.addEventListener("keydown", (event) => {
    if (event.key === "Enter" || event.key === " ") event.stopPropagation();
  });

  const standardFullscreen =
    document.fullscreenEnabled && typeof root.requestFullscreen === "function";
  const webkitFullscreen =
    document.webkitFullscreenEnabled &&
    typeof root.webkitRequestFullscreen === "function";
  if (!standardFullscreen && !webkitFullscreen) return;

  const fullscreenElement = () =>
    document.fullscreenElement || document.webkitFullscreenElement;
  function syncFullscreenButton() {
    const fullscreen = Boolean(fullscreenElement());
    const label = fullscreen ? "Exit fullscreen" : "Enter fullscreen";
    talkControls.toggleAttribute("data-fullscreen", fullscreen);
    fullscreenButton.setAttribute("aria-label", label);
    fullscreenButton.title = label;
  }

  fullscreenButton.hidden = false;
  syncFullscreenButton();
  document.addEventListener("fullscreenchange", syncFullscreenButton);
  document.addEventListener("webkitfullscreenchange", syncFullscreenButton);

  fullscreenButton.addEventListener("click", async () => {
    fullscreenStatus.textContent = "";
    try {
      if (document.fullscreenElement) {
        await document.exitFullscreen();
      } else if (document.webkitFullscreenElement) {
        document.webkitExitFullscreen();
      } else if (standardFullscreen) {
        await root.requestFullscreen();
      } else {
        root.webkitRequestFullscreen();
      }
    } catch {
      fullscreenStatus.textContent = "Could not change fullscreen mode.";
    }
  });
})();
