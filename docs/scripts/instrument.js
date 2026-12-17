(() => {
  const THEME_KEY = "moondsp.theme";
  const TZ_KEY = "moondsp.tz";
  const MODES = ["system", "light", "dark", "scheduled"];
  const root = document.documentElement;
  const FALLBACK_ZONES = [
    "UTC",
    "Europe/London",
    "Europe/Berlin",
    "Europe/Paris",
    "Europe/Moscow",
    "Asia/Dubai",
    "Asia/Kolkata",
    "Asia/Shanghai",
    "Asia/Hong_Kong",
    "Asia/Tokyo",
    "Asia/Seoul",
    "Asia/Singapore",
    "Australia/Sydney",
    "Pacific/Auckland",
    "America/Sao_Paulo",
    "America/New_York",
    "America/Chicago",
    "America/Denver",
    "America/Los_Angeles",
    "America/Anchorage",
    "Pacific/Honolulu",
  ];

  const read = (key) => {
    try {
      return sessionStorage.getItem(key);
    } catch (_) {
      return null;
    }
  };
  const write = (key, value) => {
    try {
      sessionStorage.setItem(key, value);
    } catch (_) {}
  };

  function localZone() {
    try {
      return Intl.DateTimeFormat().resolvedOptions().timeZone || "UTC";
    } catch (_) {
      return "UTC";
    }
  }

  function hourIn(zone) {
    try {
      const parts = new Intl.DateTimeFormat("en-GB", {
        hour: "numeric",
        hour12: false,
        timeZone: zone,
      }).formatToParts(new Date());
      const hit = parts.find((part) => part.type === "hour");
      return hit ? Number(hit.value) % 24 : new Date().getHours();
    } catch (_) {
      return new Date().getHours();
    }
  }

  function zoneList() {
    let zones;
    try {
      zones = Intl.supportedValuesOf("timeZone");
    } catch (_) {
      zones = FALLBACK_ZONES.slice();
    }
    if (!Array.isArray(zones) || zones.length === 0) zones = FALLBACK_ZONES.slice();
    const local = localZone();
    if (!zones.includes(local)) zones = zones.concat([local]);
    return zones.slice().sort((a, b) => a.localeCompare(b));
  }

  function resolveTheme(mode, zone) {
    if (mode === "light" || mode === "dark") return mode;
    if (mode === "scheduled") {
      const hour = hourIn(zone);
      return hour >= 7 && hour < 19 ? "light" : "dark";
    }
    const dark =
      window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches;
    return dark ? "dark" : "light";
  }

  function paintTheme(mode) {
    const zone = read(TZ_KEY) || localZone();
    const theme = resolveTheme(mode, zone);
    root.dataset.theme = theme;
    root.dataset.themeMode = mode;
    document.querySelectorAll("[data-theme-opt]").forEach((button) => {
      button.setAttribute("aria-pressed", String(button.dataset.themeOpt === mode));
    });
    const meta = document.querySelector('meta[name="theme-color"]');
    if (meta) {
      meta.setAttribute("content", theme === "dark" ? "#070b09" : "#e6e0cf");
    }
    window.dispatchEvent(
      new CustomEvent("moondsp-theme", { detail: { theme, mode } }),
    );
  }

  function currentMode() {
    const stored = read(THEME_KEY);
    return MODES.includes(stored) ? stored : "system";
  }

  document.querySelectorAll("[data-theme-opt]").forEach((button) => {
    button.addEventListener("click", () => {
      const mode = button.dataset.themeOpt;
      if (!MODES.includes(mode)) return;
      write(THEME_KEY, mode);
      paintTheme(mode);
    });
  });

  if (window.matchMedia) {
    const query = window.matchMedia("(prefers-color-scheme: dark)");
    const onChange = () => {
      if (currentMode() === "system") paintTheme("system");
    };
    if (query.addEventListener) query.addEventListener("change", onChange);
    else if (query.addListener) query.addListener(onChange);
  }

  // Custom timezone selector (IANA zones, session-stored).
  const tzControl = document.getElementById("tz-control");
  const tzButton = document.getElementById("tz-button");
  const tzLabel = document.getElementById("tz-label");
  const tzMenu = document.getElementById("tz-list");
  const tzPop = document.getElementById("tz-pop");
  const tzSearch = document.getElementById("tz-search");
  const tzClock = document.getElementById("tz-clock");
  let activeZone = read(TZ_KEY) || localZone();
  let tzActiveIndex = 0;
  let tzShown = [];

  function zoneDisplay(zone) {
    return zone.replace(/_/g, " ");
  }

  function pad2(value) {
    return String(value).padStart(2, "0");
  }

  function updateClock() {
    if (!tzClock) return;
    try {
      const parts = new Intl.DateTimeFormat("en-GB", {
        hour: "2-digit",
        minute: "2-digit",
        second: "2-digit",
        hour12: false,
        timeZone: activeZone,
        timeZoneName: "short",
      }).formatToParts(new Date());
      const pick = (type) => {
        const hit = parts.find((part) => part.type === type);
        return hit ? hit.value : "";
      };
      tzClock.textContent = `${pad2(Number(pick("hour")) % 24)}:${pad2(Number(pick("minute")))}:${pad2(Number(pick("second")))} ${pick("timeZoneName")}`;
    } catch (_) {
      tzClock.textContent = "--:--:--";
    }
  }

  function renderTzOptions(filter) {
    if (!tzMenu) return;
    const query = (filter || "").trim().toLowerCase();
    tzShown = zoneList().filter((zone) => !query || zone.toLowerCase().includes(query));
    tzMenu.textContent = "";
    if (tzShown.length === 0) {
      const empty = document.createElement("li");
      empty.className = "tz-option";
      empty.textContent = "No matching zone";
      tzMenu.appendChild(empty);
      return;
    }
    tzActiveIndex = Math.min(tzActiveIndex, tzShown.length - 1);
    tzShown.forEach((zone, index) => {
      const item = document.createElement("li");
      item.className = "tz-option" + (zone === activeZone ? " active" : "");
      item.setAttribute("role", "option");
      item.setAttribute("aria-selected", String(zone === activeZone));
      item.dataset.zone = zone;
      if (index === tzActiveIndex) item.classList.add("active");
      item.textContent = zoneDisplay(zone);
      item.addEventListener("click", () => selectZone(zone));
      tzMenu.appendChild(item);
    });
  }

  function selectZone(zone) {
    activeZone = zone;
    write(TZ_KEY, zone);
    if (tzLabel) tzLabel.textContent = zoneDisplay(zone);
    if (tzButton) tzButton.title = zone;
    closeTz();
    paintTheme(currentMode());
    updateClock();
  }

  function openTz() {
    if (!tzControl || !tzPop) return;
    tzControl.classList.add("open");
    if (tzButton) tzButton.setAttribute("aria-expanded", "true");
    tzPop.hidden = false;
    tzActiveIndex = Math.max(0, zoneList().indexOf(activeZone));
    renderTzOptions(tzSearch ? tzSearch.value : "");
    if (tzSearch) {
      tzSearch.focus();
      const option = tzMenu.children[tzActiveIndex];
      if (option && option.scrollIntoView) option.scrollIntoView({ block: "nearest" });
    }
  }

  function closeTz() {
    if (!tzControl || !tzPop) return;
    tzControl.classList.remove("open");
    if (tzButton) tzButton.setAttribute("aria-expanded", "false");
    tzPop.hidden = true;
  }

  if (tzControl && tzButton && tzMenu && tzPop) {
    if (tzLabel) tzLabel.textContent = zoneDisplay(activeZone);
    tzButton.title = activeZone;
    tzButton.addEventListener("click", () => {
      if (tzControl.classList.contains("open")) closeTz();
      else openTz();
    });
    if (tzSearch) {
      tzSearch.addEventListener("input", () => {
        tzActiveIndex = 0;
        renderTzOptions(tzSearch.value);
      });
      tzSearch.addEventListener("keydown", (event) => {
        if (event.key === "ArrowDown") {
          event.preventDefault();
          if (tzActiveIndex + 1 < tzShown.length) {
            tzActiveIndex += 1;
            renderTzOptions(tzSearch.value);
            const option = tzMenu.children[tzActiveIndex];
            if (option && option.scrollIntoView) option.scrollIntoView({ block: "nearest" });
          }
        } else if (event.key === "ArrowUp") {
          event.preventDefault();
          if (tzActiveIndex > 0) {
            tzActiveIndex -= 1;
            renderTzOptions(tzSearch.value);
            const option = tzMenu.children[tzActiveIndex];
            if (option && option.scrollIntoView) option.scrollIntoView({ block: "nearest" });
          }
        } else if (event.key === "Enter") {
          event.preventDefault();
          if (tzShown[tzActiveIndex]) selectZone(tzShown[tzActiveIndex]);
        } else if (event.key === "Escape") {
          event.preventDefault();
          closeTz();
          tzButton.focus();
        }
      });
    }
    document.addEventListener("pointerdown", (event) => {
      if (!tzControl.contains(event.target)) closeTz();
    });
    tzMenu.addEventListener("click", (event) => event.stopPropagation());
  }

  // Page scrollbar: hidden thumb while at the top.
  const markTop = () => {
    root.classList.toggle("at-top", window.scrollY === 0);
  };
  window.addEventListener("scroll", markTop, { passive: true });
  markTop();

  // No ghost dragging and no whole-page select-all outside inputs or code.
  let lastCodeBlock = null;
  document.addEventListener(
    "pointerdown",
    (event) => {
      const target = event.target;
      lastCodeBlock =
        target && target.closest ? target.closest("pre") : null;
    },
    true,
  );
  document.addEventListener("dragstart", (event) => {
    const target = event.target;
    if (target && target.closest && target.closest("img, svg, canvas, a")) {
      event.preventDefault();
    }
  });
  document.addEventListener("keydown", (event) => {
    if (!(event.ctrlKey || event.metaKey)) return;
    if (event.key.toLowerCase() !== "a") return;
    const target = event.target;
    const tag = target && target.tagName ? target.tagName : "";
    if (tag === "INPUT" || tag === "TEXTAREA" || (target && target.isContentEditable)) {
      return;
    }
    event.preventDefault();
    const pre =
      (target && target.closest ? target.closest("pre") : null) || lastCodeBlock;
    if (pre) {
      const range = document.createRange();
      range.selectNodeContents(pre);
      const selection = window.getSelection();
      if (selection) {
        selection.removeAllRanges();
        selection.addRange(range);
      }
    }
  });

  // Boot the faceplate state and timers.
  activeZone = read(TZ_KEY) || localZone();
  paintTheme(currentMode());
  updateClock();
  window.setInterval(() => {
    updateClock();
    if (currentMode() === "scheduled") paintTheme("scheduled");
  }, 15000);
  if (document.fonts && document.fonts.ready) {
    document.fonts.ready.then(() => {
      window.dispatchEvent(new CustomEvent("moondsp-fonts"));
    });
  }
})();
