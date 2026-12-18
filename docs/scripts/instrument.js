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

  // Code blocks: MoonBit token colours and a copy key. Static source stays
  // untouched for the snippet checker; only the rendered DOM is decorated.
  function escapeMarkup(text) {
    return text
      .replace(/&/g, "&amp;")
      .replace(/</g, "&lt;")
      .replace(/>/g, "&gt;");
  }

  function highlightMoonBit(text) {
    const pattern =
      /(\/\/[^\n]*)|("(?:\\[\s\S]|[^"\\])*")|(@[A-Za-z_][A-Za-z0-9_]*)|(\b(?:fn|let|mut|for|in|if|else|match|test|assert_eq|assert_true|raise|return|while|break|struct|enum|pub|true|false|typealias)\b)|(\b\d+(?:\.\d+)?(?:[eE][-+]?\d+)?\b)|(\b[A-Z][A-Za-z0-9_]*\b)|(\b[A-Za-z_][A-Za-z0-9_]*(?=\())/g;
    let out = "";
    let last = 0;
    let hit;
    while ((hit = pattern.exec(text))) {
      out += escapeMarkup(text.slice(last, hit.index));
      let cls = "tok-fn";
      if (hit[1]) cls = "tok-com";
      else if (hit[2]) cls = "tok-str";
      else if (hit[3]) cls = "tok-att";
      else if (hit[4]) cls = "tok-kw";
      else if (hit[5]) cls = "tok-num";
      else if (hit[6]) cls = "tok-type";
      out += '<span class="' + cls + '">' + escapeMarkup(hit[0]) + "</span>";
      last = pattern.lastIndex;
    }
    out += escapeMarkup(text.slice(last));
    return out;
  }

  function decorateCodeBlocks() {
    document
      .querySelectorAll('.code-unit pre[data-lang="mbt"] code')
      .forEach((code) => {
        if (code.dataset.decorated === "true") return;
        const source = code.textContent || "";
        code.dataset.decorated = "true";
        code.innerHTML = highlightMoonBit(source);
        const unit = code.closest(".code-unit");
        const label = unit ? unit.querySelector(".unit-label") : null;
        if (!label) return;
        const button = document.createElement("button");
        button.type = "button";
        button.className = "copy-btn";
        button.textContent = "Copy";
        button.setAttribute("aria-label", "Copy this code block");
        button.addEventListener("click", () => {
          const restore = () => {
            button.dataset.copied = "false";
            button.textContent = "Copy";
          };
          const mark = () => {
            button.dataset.copied = "true";
            button.textContent = "Copied";
            window.setTimeout(restore, 1500);
          };
          if (navigator.clipboard && navigator.clipboard.writeText) {
            navigator.clipboard.writeText(source).then(mark).catch(() => {
              button.textContent = "Select";
              window.setTimeout(restore, 1500);
            });
          } else {
            button.textContent = "Select";
            window.setTimeout(restore, 1500);
          }
        });
        label.appendChild(button);
      });
  }

  // API reference filter: narrow declarations by name, signature or comment.
  function wireApiFilter() {
    const input = document.getElementById("api-filter");
    if (!input) return;
    const count = document.getElementById("api-match");
    const empty = document.getElementById("api-empty");
    const rows = Array.from(document.querySelectorAll(".api-pkg .decl"));
    const sections = Array.from(document.querySelectorAll(".api-pkg"));
    const total = rows.length;
    const apply = () => {
      const query = input.value.trim().toLowerCase();
      let shown = 0;
      rows.forEach((row) => {
        const hit = !query || (row.textContent || "").toLowerCase().includes(query);
        row.hidden = !hit;
        if (hit) shown += 1;
      });
      sections.forEach((section) => {
        const any = Array.from(section.querySelectorAll(".decl")).some(
          (row) => !row.hidden,
        );
        section.hidden = !any;
      });
      if (count) count.textContent = shown + " / " + total;
      if (empty) empty.hidden = shown !== 0;
    };
    input.addEventListener("input", apply);
    input.addEventListener("keydown", (event) => {
      if (event.key === "Escape") {
        input.value = "";
        apply();
        input.blur();
      }
    });
    apply();
  }

  // Highlight the active guide section or package while scrolling.
  function wireScrollSpy() {
    const links = Array.from(
      document.querySelectorAll('.toc a[href^="#"], .pkg-bay a[href^="#"]'),
    );
    if (links.length === 0) return;
    const map = new Map();
    links.forEach((link) => {
      const id = (link.getAttribute("href") || "").slice(1);
      const target = document.getElementById(id);
      if (target) map.set(target, link);
    });
    if (map.size === 0) return;
    const setActive = (current) => {
      links.forEach((link) => {
        if (link === current) link.setAttribute("aria-current", "true");
        else link.removeAttribute("aria-current");
      });
    };
    const hashTarget = document.getElementById(location.hash.slice(1));
    setActive(map.get(hashTarget) || map.values().next().value);
    if (!("IntersectionObserver" in window)) return;
    const observer = new IntersectionObserver(
      (entries) => {
        let best = null;
        entries.forEach((entry) => {
          if (!entry.isIntersecting) return;
          if (!best || entry.intersectionRatio > best.intersectionRatio) {
            best = entry;
          }
        });
        if (best) setActive(map.get(best.target));
      },
      { rootMargin: "-18% 0px -62% 0px", threshold: [0, 0.15, 0.4, 0.75] },
    );
    map.forEach((_, target) => observer.observe(target));
  }

  decorateCodeBlocks();
  wireApiFilter();
  wireScrollSpy();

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
