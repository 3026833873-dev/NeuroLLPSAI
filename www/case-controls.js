(() => {
  const demoButtons = {
    demo_low: "low",
    demo_high: "high",
    demo_boundary: "boundary",
    go_report_demo: "preview"
  };
  const clinicalRadios = new Set(["age_group", "mycn_status"]);
  let revision = 0;
  let lastReplacement = 0;
  const lastEdit = new Map();

  function send(action) {
    if (!window.Shiny?.shinyapp?.isConnected()) return;
    revision += 1;
    if (action.type === "edit") lastEdit.set(action.field, revision);
    if (action.type === "upload" || (action.type === "demo" && action.name !== "preview")) {
      lastReplacement = revision;
    }
    Shiny.setInputValue("case_action", { ...action, revision }, { priority: "event" });
  }

  // Native input events identify edits. Setting a form control from the server
  // must not turn a newly computed example back into an unsubmitted draft.
  document.addEventListener("input", ({ target, isTrusted }) => {
    if (isTrusted && (target.id === "sample_id" || target.id.startsWith("manual_"))) {
      send({ type: "edit", field: target.id, value: target.value });
    }
  });
  // Shiny dispatches a jQuery change after a drop and a native change from the picker.
  $(document).on("change", "#csv_file", ({ target }) => {
    const files = target.files;
    if (files?.length) {
      send({ type: "upload", name: files[0].name, size: files[0].size, count: files.length });
    }
  });
  document.addEventListener("change", ({ target, isTrusted }) => {
    if (isTrusted && (target.id === "inss_stage" || clinicalRadios.has(target.name))) {
      send({ type: "edit", field: target.name || target.id, value: target.value });
    }
  }, true);
  document.addEventListener("click", event => {
    const button = event.target.closest("button[id], a[id]");
    if (!button) return;
    if (Object.hasOwn(demoButtons, button.id)) {
      send({ type: "demo", name: demoButtons[button.id] });
    } else if (button.id === "run_ai") {
      send({ type: "run" });
    }
  });

  function setValue(id, value) {
    const element = document.getElementById(id);
    if (element) element.value = value;
  }

  $(function () {
    const toggle = document.querySelector(".navbar-toggle");
    const menu = document.querySelector(".navbar-collapse");
    if (toggle && menu) {
      toggle.setAttribute("aria-label", "页面导航");
      toggle.setAttribute("aria-controls", menu.id);
      toggle.setAttribute("aria-expanded", "false");
      $("#tabs a").on("click", () => {
        if (toggle.getAttribute("aria-expanded") !== "true") return;
        const close = () => $(menu).collapse("hide");
        if (menu.classList.contains("collapsing")) {
          $(menu).one("shown.bs.collapse", close);
        } else {
          close();
        }
      });
    }
    $("#tabs a").on("shown.bs.tab", () => window.scrollTo(0, 0));

    const results = document.getElementById("assessment_results");
    const jump = document.getElementById("mobile_result_jump");
    if (results && jump && "IntersectionObserver" in window) {
      const observer = new IntersectionObserver(([entry]) => {
        jump.classList.toggle("result-in-view", entry.isIntersecting);
      }, { rootMargin: "0px 0px -35% 0px" });
      observer.observe(results);
    }
  });

  $(document).on("shiny:connected", () => {
    Shiny.addCustomMessageHandler("neuro-case-controls", message => {
      if (message.revision < lastReplacement) return;
      const canSync = field => (lastEdit.get(field) ?? 0) <= message.revision;
      for (const name of clinicalRadios) {
        if (!canSync(name) || message[name] == null) continue;
        for (const radio of document.querySelectorAll(`input[name="${name}"]`)) {
          radio.checked = radio.value === message[name];
        }
      }
      for (const id of ["inss_stage", "sample_id"]) {
        if (canSync(id) && message[id] != null) setValue(id, message[id]);
      }
      for (const [gene, value] of Object.entries(message.genes)) {
        if (canSync("manual_" + gene)) setValue("manual_" + gene, value);
      }
      if (message.clear_file) {
        const file = document.getElementById("csv_file");
        file.value = "";
        const filename = file.closest(".input-group")?.querySelector('input[type="text"]');
        if (filename) filename.value = "";
        const progress = document.getElementById("csv_file_progress");
        if (progress) progress.style.visibility = "hidden";
      }
    });
  });
})();
