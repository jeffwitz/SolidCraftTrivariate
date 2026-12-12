// Progressive enhancement: preserve the Sphinx image links and captions.
document.addEventListener("DOMContentLoaded", () => {
  if (!window.HTMLDialogElement) return;
  const dialog = document.createElement("dialog");
  dialog.className = "atlas-view";
  dialog.setAttribute("aria-label", "Enlarged illustration");
  const bar = document.createElement("div");
  const surface = document.createElement("div");
  const picture = document.createElement("img");
  const close = document.createElement("button");
  const zoom = document.createElement("button");
  const source = document.createElement("a");
  source.textContent = "Open original";
  source.target = "_blank";
  source.rel = "noopener";
  close.textContent = "Close ×";
  close.onclick = () => dialog.close();
  zoom.onclick = () => {
    zoom.textContent = surface.classList.toggle("zoomed") ? "Fit" : "Zoom +";
  };
  bar.append(zoom, source, close);

  dialog.append(bar, surface);
  document.body.append(dialog);

  for (const figure of document.querySelectorAll(".rst-content figure")) {
    const img = figure.querySelector("img");
    if (!img) continue;
    const show = () => {
      picture.src = source.href = img.currentSrc || img.src;
      picture.alt = img.alt;
      surface.append(picture);
      surface.classList.remove("zoomed");
      zoom.textContent = "Zoom +";
      dialog.showModal();
      surface.scrollTo(0, 0);
      close.focus();
    };
    const button = document.createElement("button");
    button.className = "atlas-expand";
    button.textContent = "Enlarge ↗";
    button.setAttribute("aria-label", "Enlarge figure: " + img.alt);
    button.onclick = show;
    figure.append(button);
    if (!img.closest("a")) {
      img.style.cursor = "zoom-in";
      img.addEventListener("click", show);
    }
  }
});
