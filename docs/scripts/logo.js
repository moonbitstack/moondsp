/* Logo variant picker.
   Every load uses the Phosphor Scope mark; 3% of loads show the Wave
   Terminator instead. Add ?logo=wave or ?logo=scope to force a variant. */
(() => {
  const root = document.documentElement;
  const pick = new URLSearchParams(location.search).get("logo");
  const alt =
    pick === "wave" || pick === "e"
      ? true
      : pick === "scope" || pick === "a"
        ? false
        : Math.random() < 0.03;
  if (!alt) return;

  const ALT = "./assets/logo-alt.svg";
  root.dataset.logo = "alt";

  const preload = document.createElement("link");
  preload.rel = "preload";
  preload.as = "image";
  preload.href = ALT;
  document.head.appendChild(preload);

  const swap = () => {
    for (const img of document.querySelectorAll("img[data-logo]")) {
      img.src = ALT;
    }
    const icon = document.querySelector('link[rel="icon"]');
    if (icon) icon.href = ALT;
    delete root.dataset.logo;
  };

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", swap, { once: true });
  } else {
    swap();
  }
})();
