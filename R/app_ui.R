#' Add External Resources to the Shiny Application
#'
#' This internal function adds external resources such as CSS, JS,
#' and favicon to the Shiny app. It also sets up resource paths
#' for static files within the `app/www` directory.
#'
#' @import shiny
#' @name golem_add_external_resources
#' @export
#'
golem_add_external_resources <- function() {
  shiny::addResourcePath(
    "www",
    app_sys("app/www")
  )

  shiny::tags$head(
    shiny::tags$script(shiny::HTML("
      (function () {
        function unlockProtVisButton(button) {
          if (!button) return;
          button.disabled = false;
          button.dataset.pvRunning = 'false';
          if (button.dataset.pvOriginalLabel) {
            button.innerHTML = button.dataset.pvOriginalLabel;
          }
          button.classList.remove('pv-running');
        }

        function unlockProtVisButtons() {
          document.querySelectorAll('button.pv-run-button[data-pv-running=\"true\"]').forEach(function (button) {
            unlockProtVisButton(button);
          });
        }

        function registerProtVisRunButtonHandler() {
          if (!window.Shiny || window.protvisRunButtonHandlerRegistered) return;
          window.Shiny.addCustomMessageHandler('protvis-unlock-run-button', function (message) {
            if (message && message.id) {
              unlockProtVisButton(document.getElementById(message.id));
            } else {
              unlockProtVisButtons();
            }
          });
          window.protvisRunButtonHandlerRegistered = true;
        }

        document.addEventListener('click', function (event) {
          var button = event.target.closest('button.pv-run-button');
          if (!button) return;
          if (button.dataset.pvRunning === 'true') {
            event.preventDefault();
            event.stopImmediatePropagation();
            return false;
          }
          button.dataset.pvRunning = 'true';
          button.dataset.pvOriginalLabel = button.innerHTML;
          button.disabled = true;
          button.classList.add('pv-running');
        }, true);

        registerProtVisRunButtonHandler();
        document.addEventListener('DOMContentLoaded', registerProtVisRunButtonHandler);
        document.addEventListener('shiny:connected', registerProtVisRunButtonHandler);
        document.addEventListener('shiny:idle', unlockProtVisButtons);
        if (window.jQuery) {
          window.jQuery(document).on('shiny:connected.protvisRunButtons', registerProtVisRunButtonHandler);
          window.jQuery(document).on('shiny:idle.protvisRunButtons', unlockProtVisButtons);
        }
      }());
    ")),
    shiny::tags$link(
      rel = "icon",
      type = "image/x-icon",
      href = "https://raw.githubusercontent.com/anhuikylin/ProtVis/dev/app/www/ProtVis_ico.ico"
    ),
    shiny::tags$style(shiny::HTML("
      :root {
        --pv-bg: #f1f5f9;
        --pv-surface: #ffffff;
        --pv-surface-soft: #f8fafc;
        --pv-border: #e2e8f0;
        --pv-primary: #0f62fe;
        --pv-primary-soft: rgba(15, 98, 254, 0.09);
        --pv-text: #0f172a;
        --pv-muted: #475569;
        --pv-shadow: 0 12px 32px rgba(31, 52, 71, 0.08);
      }

      body {
        background:
          radial-gradient(circle at top left, rgba(23, 135, 201, 0.08), transparent 32rem),
          linear-gradient(180deg, #f8fbff 0%, var(--pv-bg) 100%);
        color: var(--pv-text);
      }

      .navbar {
        position: sticky;
        top: 0;
        z-index: 5000 !important;
        overflow: visible !important;
        background: rgba(255, 255, 255, 0.94) !important;
        border-bottom: 1px solid var(--pv-border);
        box-shadow: 0 8px 24px rgba(31, 52, 71, 0.07);
        backdrop-filter: blur(12px);
      }

      /* Keep navigation menus above module cards and page content.  Bootstrap
         creates nested stacking contexts for the navbar/collapse; raising
         each layer prevents the open menu from being visually covered. */
      .navbar .container,
      .navbar .container-fluid,
      .navbar .navbar-collapse,
      .navbar .navbar-nav,
      .navbar .nav-item,
      .navbar .dropdown {
        position: relative;
        z-index: 5001;
        overflow: visible !important;
      }

      .navbar .dropdown-menu {
        position: absolute;
        z-index: 6000 !important;
        margin-top: 0.25rem;
        isolation: isolate;
      }

      /* bslib's page navbar can create a clipping/stacking context around
         the collapse container. Keep an open menu anchored below its item
         and above the application body. */
      .bslib-page-navbar,
      .bslib-page-navbar > .navbar,
      .bslib-page-navbar .navbar-collapse {
        overflow: visible !important;
        z-index: 5000 !important;
      }

      .bslib-page-navbar .dropdown-menu.show,
      .navbar .dropdown-menu.show {
        display: block !important;
        top: 100% !important;
        bottom: auto !important;
        transform: none !important;
        pointer-events: auto;
      }

      .bslib-page-navbar + * {
        position: relative;
        z-index: 1;
      }

      .navbar-brand,
      .navbar-nav .nav-link {
        color: var(--pv-text) !important;
      }

      .navbar-nav .nav-link.active,
      .navbar-nav .nav-link.show,
      .navbar-nav .nav-link:focus,
      .navbar-nav .nav-link:hover {
        color: var(--pv-primary) !important;
      }

      .navbar-nav .nav-link.active {
        border-bottom: 2px solid var(--pv-primary);
        font-weight: 800;
      }

      .dropdown-menu {
        border: 1px solid var(--pv-border);
        border-radius: 16px;
        box-shadow: var(--pv-shadow);
        padding: 0.45rem;
        z-index: 3000;
      }

      .modal {
        z-index: 4000 !important;
      }

      .modal-backdrop {
        z-index: 3990 !important;
      }

      .modal-content {
        background: #ffffff;
        border: 1px solid var(--pv-border);
        border-radius: 16px;
        box-shadow: 0 18px 48px rgba(31, 52, 71, 0.18);
      }

      .modal-header,
      .modal-footer {
        border-color: var(--pv-border);
      }

      .dropdown-item {
        border-radius: 10px;
        color: var(--pv-text);
      }

      .dropdown-item:hover,
      .dropdown-item:focus,
      .dropdown-item.active {
        background: var(--pv-primary-soft);
        color: var(--pv-primary);
      }

      .card,
      .bslib-card,
      .well,
      .panel,
      .accordion,
      .accordion-item {
        border-color: var(--pv-border) !important;
        border-radius: 18px !important;
        box-shadow: 0 10px 26px rgba(31, 52, 71, 0.06);
      }

      .card,
      .bslib-card,
      .accordion-item {
        background: var(--pv-surface);
      }

      .card-header,
      .accordion-button {
        background: var(--pv-surface-soft) !important;
        color: var(--pv-text) !important;
        font-weight: 750;
      }

      .accordion-button:not(.collapsed) {
        background: var(--pv-primary-soft) !important;
        color: var(--pv-primary) !important;
        box-shadow: none;
      }

      .bslib-sidebar-layout > .sidebar,
      .sidebar {
        background: rgba(255, 255, 255, 0.92) !important;
        border-color: var(--pv-border) !important;
      }

      .form-control,
      .form-select,
      .selectize-input,
      .selectize-dropdown,
      .shiny-input-container input,
      .shiny-input-container select {
        border-color: #cfe0ee !important;
        border-radius: 12px !important;
      }

      .form-control:focus,
      .form-select:focus,
      .selectize-input.focus {
        border-color: var(--pv-primary) !important;
        box-shadow: 0 0 0 0.22rem rgba(23, 135, 201, 0.14) !important;
      }

      .btn {
        border-radius: 12px;
        font-weight: 700;
      }

      .btn-primary,
      .btn-success {
        border-color: var(--pv-primary) !important;
        background: linear-gradient(135deg, #22a5df 0%, var(--pv-primary) 100%) !important;
        box-shadow: 0 8px 18px rgba(23, 135, 201, 0.18);
      }

      .btn-outline-primary {
        border-color: #9ccce8 !important;
        color: var(--pv-primary) !important;
        background: #ffffff !important;
      }

      .btn-outline-primary:hover {
        color: #ffffff !important;
        background: var(--pv-primary) !important;
      }

      table.dataTable {
        border-radius: 14px;
        overflow: hidden;
      }

      table.dataTable thead th {
        background: var(--pv-surface-soft);
        color: var(--pv-text);
        border-bottom: 1px solid var(--pv-border) !important;
      }

      /* Only the active home page fills the space below the wrapping navbar. */
      body:has(.tab-pane.active > .pv-home) {
        min-height: 100dvh;
        display: flex;
        flex-direction: column;
      }
      body :is(.container-fluid, .tab-content):has(> .tab-pane.active > .pv-home),
      body > .container-fluid:has(.tab-pane.active > .pv-home),
      .tab-pane.active:has(> .pv-home) {
        display: flex;
        flex-direction: column;
        flex: 1 0 auto;
      }
      .pv-home {
        flex: 1 0 auto;
        display: grid;
        grid-template-rows: 1fr auto;
        gap: clamp(16px, 3vh, 36px);
        padding: clamp(16px, 4vh, 56px) clamp(12px, 4vw, 90px);
        color: #183952;
      }
      .pv-home-intro {
        display: grid;
        grid-template-columns: 1fr 1.1fr;
        align-items: center;
        padding: clamp(24px, 4vh, 64px) 4vw;
        border-radius: 24px;
        background: linear-gradient(115deg, #fff 12%, #f3faff 56%, #e8f7fa);
        border: 1px solid #dbe9f1;
      }
      .pv-home h1 {
        font-size: clamp(38px, min(5.1vw, 9vh), 94px);
        font-weight: 750;
        letter-spacing: -.045em;
        line-height: 1.07;
        margin: 0;
        color: #193b55;
      }
      .pv-home h1 span { display:block; color:#147cab; }
      .pv-home p {
        margin: 1.3em 0;
        color: #506b80;
        font-size: clamp(16px, 1.15vw, 22px);
        max-width: 40ch;
        line-height: 1.55;
      }
      .pv-home a { color:#146c99; font-weight:600; text-underline-offset:4px; }
      .pv-home-art { width:100%; max-height:46vh; }
      .pv-home-actions {
        display:grid;
        grid-template-columns:repeat(3,minmax(0,1fr));
        gap:clamp(12px,1.4vw,28px);
      }
      .pv-home-actions button {
        text-align:left;
        color:#1a3b54;
        background:#fff;
        border:1px solid #dbe6f0;
        border-radius:18px;
        padding:clamp(18px,3vh,38px) clamp(16px,2vw,42px);
        font-size:clamp(17px,1.25vw,23px);
        font-weight:650;
        line-height:1.35;
        --accent:#256bb0;
        --tint:#e9f3ff;
      }
      .pv-home-actions button:nth-child(2) { --accent:#117972; --tint:#def6f1; }
      .pv-home-actions button:nth-child(3) { --accent:#6956a4; --tint:#f0ecff; }
      .pv-home-actions button:is(:hover,:focus-visible) { border-color:var(--accent); background:var(--tint); }
      .pv-home-actions small {
        display:block;
        color:#536b80;
        font-size:clamp(14px,1vw,18px);
        margin-top:.45em;
        font-weight:400;
      }
      .pv-home-mark {
        display:grid;
        place-items:center;
        width:2.1em;
        height:2.1em;
        border-radius:12px;
        background:var(--tint);
        color:var(--accent);
        margin-bottom:.7em;
      }
      .pv-home-actions button::before { content:'→'; float:right; color:var(--accent); margin-top:.3em; }
      @media (min-width:851px) and (max-height:700px) {
        .pv-home { padding-block:10px; gap:12px; }
        .pv-home-intro { padding-block:16px; }
        .pv-home-art { max-height:39vh; }
        .pv-home-actions button { padding-block:12px; }
        .pv-home-mark { margin-bottom:.35em; }
      }
      @media (max-width:850px) {
        .pv-home { padding:14px 0; }
        .pv-home-intro, .pv-home-actions { grid-template-columns:1fr; }
        .pv-home-art { display:none; }
        .pv-home-mark { float:left; margin:0 14px 0 0; }
        .pv-home-actions button::before { display:none; }
      }
    ")),
    shiny::tags$link(rel = "stylesheet", type = "text/css", href = "www/protvis-theme.css"), shiny::tags$script(shiny::HTML("
      (function () {
        function updateSageNavigation(visible) {
          var link = document.querySelector('a.nav-link[data-value=\"sage_search\"]');
          if (!link) return;
          var item = link.closest('.nav-item') || link.parentElement;
          if (item) item.style.display = visible ? '' : 'none';
          if (!visible && link.classList.contains('active')) {
            var project = document.querySelector('[data-value=\"project_init\"]');
            if (project) project.click();
          }
        }

        function updateSearchNavigation() {
          var source = document.getElementById('project_init-data_source');
          updateSageNavigation(Boolean(source && source.value === 'Raw'));
        }

        function findDataInputLink() {
          var link = document.querySelector('a.nav-link[data-value=\"data_input\"]') ||
            document.querySelector('button.nav-link[data-value=\"data_input\"]') ||
            document.querySelector('.nav-link[data-value=\"data_input\"]');
          if (link) return link;

          // bslib/Bootstrap versions differ in where data-value is attached.
          // The label is unique, so use it as a safe fallback.
          var candidates = document.querySelectorAll('.dropdown-menu a, .dropdown-menu button');
          for (var i = 0; i < candidates.length; i += 1) {
            if (candidates[i].textContent.trim() === 'MaxQuant Output Preparation') {
              return candidates[i];
            }
          }
          return null;
        }

        function updateDataInputNavigation(visibleOverride) {
          var source = document.getElementById('project_init-data_source');
          var link = findDataInputLink();
          if (!link) return;
          var visible = typeof visibleOverride === 'boolean' ?
            visibleOverride : Boolean(source && source.value === 'MaxQuant');
          var item = link.closest('li') || link.closest('.nav-item') || link.parentElement;
          link.style.display = visible ? '' : 'none';
          link.hidden = !visible;
          link.setAttribute('aria-hidden', visible ? 'false' : 'true');
          if (item) {
            item.style.display = visible ? '' : 'none';
            item.hidden = !visible;
            item.setAttribute('aria-hidden', visible ? 'false' : 'true');
          }
          // Always restore the parent Pre-processing dropdown. Only its
          // MaxQuant-specific child is conditional.
          var menu = item && item.closest('li.dropdown');
          if (menu) {
            menu.style.display = '';
            menu.hidden = false;
            menu.setAttribute('aria-hidden', 'false');
          }
          if (!visible && link.classList.contains('active')) {
            var project = document.querySelector('[data-value=\"project_init\"]');
            if (project) project.click();
          }
        }

        function updatePreprocessingNavigation() {
          // Pre-processing contains source-independent steps and must remain
          // available for Raw and every other supported data source.
          updateDataInputNavigation();
        }
        function registerProtvisNavigationHandlers() {
          if (!window.Shiny || window.protvisNavigationHandlersRegistered) return;
          window.Shiny.addCustomMessageHandler('protvis-sage-nav', function (message) {
            updateSageNavigation(Boolean(message && message.visible));
          });
          window.Shiny.addCustomMessageHandler('protvis-data-input-nav', function (message) {
            updateDataInputNavigation(Boolean(message && message.visible));
          });
          window.protvisNavigationHandlersRegistered = true;
        }
        registerProtvisNavigationHandlers();
        document.addEventListener('DOMContentLoaded', updatePreprocessingNavigation);
        document.addEventListener('DOMContentLoaded', updateSearchNavigation);
        document.addEventListener('shiny:connected', function () {
          registerProtvisNavigationHandlers();
          updatePreprocessingNavigation();
          updateSearchNavigation();
        });
        if (window.jQuery) {
          $(document).on('shiny:inputchanged', function (event) {
            if (event.name === 'project_init-data_source') {
              window.setTimeout(function () {
                updatePreprocessingNavigation();
                updateSearchNavigation();
              }, 0);
            }
          });
          $(document).on('change', '#project_init-data_source', function () {
            window.setTimeout(function () {
              updatePreprocessingNavigation();
              updateSearchNavigation();
            }, 0);
          });
        }
        window.setTimeout(function () {
          updatePreprocessingNavigation();
          updateSearchNavigation();
        }, 1000);
      }());
    "))
  )
}

#' ProtVis Homepage
#'
#' Builds the static, workflow-oriented landing page without coupling it to
#' any server-side reactive state.
#'
#' @keywords internal
protvis_homepage <- function() {
  route <- function(tab, icon, label, description, hint) {
    shiny::tags$button(
      type = "button", title = hint, `data-route` = tab,
      onclick = "document.querySelector('#protvis_nav [data-value=project_init]').click();
                 document.querySelector('#init_route [data-value=\"' + this.dataset.route + '\"]').click();",
      shiny::span(class = "pv-home-mark", bsicons::bs_icon(icon)),
      label, shiny::tags$small(description)
    )
  }

  shiny::div(
    class = "pv-home",
    shiny::tags$section(
      class = "pv-home-intro",
      shiny::div(
        shiny::h1("From spectra", shiny::span("to pathways")),
        shiny::p("Import spectra, identifications or abundance tables. Trace pathways back to peptide evidence and resume from a checkpoint."),
        shiny::tags$a("Open user guide ↗", href = "https://anhuikylin.github.io/ProtVis-cookbook/",
                      target = "_blank", rel = "noopener noreferrer")
      ),
      # Decorative chromatogram traces, independent of the active dataset.
      shiny::HTML("<svg class='pv-home-art' viewBox='0 0 600 340' aria-hidden='true'>
        <defs>
          <linearGradient id='pv-trace' x2='1' y2='0'>
            <stop stop-color='#66c5bf'/><stop offset='.5' stop-color='#409eda'/>
            <stop offset='1' stop-color='#9588d6'/>
          </linearGradient>
          <linearGradient id='pv-wash' x2='0' y2='1'>
            <stop stop-color='#76c3ee' stop-opacity='.55'/><stop offset='1' stop-color='#fff' stop-opacity='.12'/>
          </linearGradient>
        </defs>
        <g stroke='url(#pv-trace)' stroke-width='2.5' fill='url(#pv-wash)' stroke-linejoin='round'>
          <path d='M96 220 Q157 220 166 206 C180 191 180 118 193 118 S 208 210 230 210 C266 210 259 44 282 44 S 301 211 338 211 C370 211 362 144 382 144 S 397 206 426 206 C455 206 449 89 469 89 S 484 218 518 218 L586 220'/>
          <path opacity='.85' d='M70 246 Q129 246 143 232 C158 216 150 162 169 162 S 180 232 204 232 C238 232 242 104 260 104 S 280 231 312 231 C340 231 338 78 359 78 S 372 231 410 231 C443 231 426 153 447 153 S 461 246 505 246 H560'/>
          <path d='M42 272 Q98 272 113 262 C130 251 127 190 142 190 S 159 264 188 264 C216 264 213 144 234 144 S 245 257 283 257 C312 257 311 170 332 170 S 348 261 377 261 C401 261 403 124 422 124 S 435 272 479 272 H532'/>
          <path d='M14 298 Q63 298 78 290 C97 280 88 247 111 247 S 120 289 157 289 C186 289 186 212 205 212 S 222 290 254 290 C277 290 289 198 306 198 S 326 287 347 287 C386 287 375 242 395 242 S 405 298 449 298 H504'/>
        </g>
        <g fill='white' stroke-width='3'>
          <circle cx='193' cy='118' r='6' stroke='#56b8c6'/>
          <circle cx='282' cy='44' r='6' stroke='#419fd6'/>
          <circle cx='359' cy='78' r='6' stroke='#559adb'/>
          <circle cx='469' cy='89' r='6' stroke='#828ed8'/>
        </g>
      </svg>")
    ),
    shiny::div(
      class = "pv-home-actions",
      route("New project", "folder-plus", "New project", "Start with an example or your own files.",
            "Project dataset and sample information"),
      route("Data input", "table", "Data input", "Import a protein table or expression matrix.",
            "Tabular proteomics results can be imported here. MaxQuant Output Preparation is available under Pre-processing for MaxQuant projects."),
      route("Save and restore", "clock", "Resume project", "Continue from a saved checkpoint.",
            "Open Save and restore")
    )
  )
}

#' Application User Interface
#'
#' Defines the overall UI layout for the Shiny application including
#' navigation bars, menus, and loading UI modules.
#'
#' @param request Internal parameter for {shiny}. DO NOT REMOVE.
#'
#' @import shiny
#' @importFrom bslib nav_panel nav_menu page_navbar bs_theme layout_columns
#' @name app_ui
#' @export
#'
app_ui <- function(request) {
  version <- .protvis_package_version()
  shiny::tagList(
    shinyjs::useShinyjs(),
    golem_add_external_resources(),
    bslib::page_navbar(
      title = shiny::tags$span(
        "ProtVis",
        shiny::tags$small(
          style = "margin-left: .35rem; font-size: .7em; font-weight: 500;",
          if (identical(version, "development")) "dev" else paste0("v", version)
        )
      ),
      id = "protvis_nav",
      theme = bslib::bs_theme(
        version = 5,
        # Flat modern theme (no Lumen bevels)
        bg = "#f1f5f9",
        fg = "#0f172a",
        primary = "#0f62fe",
        secondary = "#475569",
        success = "#0284c7",
        info = "#0ea5e9"
      ),

      bslib::nav_panel(
        "Homepage",
        icon = bsicons::bs_icon("house-door-fill"),
        protvis_homepage()
      ),

      bslib::nav_panel(
        "Project init",
        value = "project_init",
        icon = bsicons::bs_icon("gear"),
        bslib::navset_tab(
          id = "init_route",
          bslib::nav_panel("New project", project_init_ui("project_init")),
          bslib::nav_panel("Data input", .pv_import_ui("mapped_import")),
          bslib::nav_panel("Save and restore",
            shiny::textInput("project_files-checkpoint_dir","Checkpoint directory",placeholder="Current project directory"),
            shiny::actionButton("project_files-save_checkpoint","Save current checkpoint"),
            shiny::actionButton("project_files-restore","Restore latest checkpoint"),
            shiny::fileInput("project_files-checkpoint_upload","Restore a trusted checkpoint (.rds)",accept=".rds"),
            shiny::uiOutput("project_files-status"),shiny::uiOutput("project_files-error_details"))
        )
      ),

      bslib::nav_panel(
        "Search",
        value = "sage_search",
        icon = bsicons::bs_icon("search"),
        bslib::navset_card_tab(
          id = "protvis_search_engines",
          bslib::nav_panel(
            "Sage",
            icon = bsicons::bs_icon("lightning-charge"),
            sage_search_ui("sage_search")
          ),
          bslib::nav_panel(
            "FragPipe",
            icon = bsicons::bs_icon("diagram-3"),
            fragpipe_search_ui("fragpipe_search")
          )
        )
      ),

      bslib::nav_menu(
        "Pre-processing",
        icon = bsicons::bs_icon("wrench"),
        bslib::nav_panel(
          "MaxQuant Output Preparation",
          value = "data_input",
          icon = bsicons::bs_icon("usb-drive"),
          data_input_ui("data_input")
        ),
        bslib::nav_panel(
          "Noise correction",
          value = "Within-group Processing",
          icon = bsicons::bs_icon("soundwave"),
          .pv_results_ui("noise_correction", correct_noise_ui("correct_noise"))
        ),
        bslib::nav_panel(
          "Data Transformation",
          icon = bsicons::bs_icon("arrow-repeat"),
          .pv_results_ui("transformation", data_transformed_ui("data_transformed"))
        ),
        bslib::nav_panel(
          "Data Imputation",
          icon = bsicons::bs_icon("patch-plus"),
          .pv_results_ui("imputation", data_imputation_ui("data_imputation"))
        ),
        bslib::nav_panel(
          "Data Normalization",
          icon = bsicons::bs_icon("sliders"),
          .pv_results_ui("normalization", data_normalization_ui("data_normalization"))
        )
      ),

      bslib::nav_menu(
        "Data summary", icon = bsicons::bs_icon("clipboard-data"),
        bslib::nav_panel("Project Dashboard", value = "project_dashboard",
          icon = bsicons::bs_icon("speedometer2"), protvis_dashboard_ui("project_dashboard")),
        bslib::nav_panel("Dataset explorer", .pv_explorer_ui("explorer")),
        bslib::nav_panel("Overview", icon = bsicons::bs_icon("clipboard-data"), .pv_results_ui("dimensionality_reduction", overview_ui("overview"))),
        bslib::nav_panel("Protein abundance", .pv_abundance_ui("abundance"))
      ),
      bslib::nav_menu(
        "Downstream analysis",
        icon = bsicons::bs_icon("bar-chart-line"),
        bslib::nav_panel("DEP analysis", icon = bsicons::bs_icon("graph-up-arrow"), .pv_results_ui("differential_analysis", DEP_analysis_ui("DEP_analysis"))),
        bslib::nav_panel(
          "Enrichment analysis",
          icon = bsicons::bs_icon("diagram-3"),
          .pv_results_ui("enrichment", enrichment_analysis_ui("enrichment_analysis"))
        ),
        bslib::nav_panel("GSEA analysis", icon = bsicons::bs_icon("activity"), .pv_results_ui("gsea", gsea_ui("gsea"))),
        bslib::nav_panel("Correlation network", .pv_results_ui("network")),
        bslib::nav_panel("Pathview", icon = bsicons::bs_icon("signpost-2"), pathview_ui("pathview"))
      ),

      bslib::nav_menu(
        "Multi-omics",
        icon = bsicons::bs_icon("database-gear"),
        bslib::nav_panel(
          "Expression Profile",
          icon = bsicons::bs_icon("bezier2"),
          Expression_profile_ui("Expression_profile")
        ),
        bslib::nav_panel(
          "WGCNA",
          icon = bsicons::bs_icon("diagram-2"),
          wgcna_ui("wgcna")
        ),
        bslib::nav_panel(
          "Metaproteomics",
          icon = bsicons::bs_icon("layers"),
          metaproteomics_ui("metaproteomics")
        ),
        bslib::nav_panel("Nine Quadrant", icon = bsicons::bs_icon("grid-3x3-gap"), nine_quadrant_ui("nine")),
        bslib::nav_panel(
          title = "Co-enrichment",
          icon = bsicons::bs_icon("diagram-3"),
          co_enrichment_ui("co_enrichment")
        ),
        bslib::nav_panel("Venn", icon = bsicons::bs_icon("diagram-3-fill"), venn_ui("venn")),
        bslib::nav_panel(
          "Multi-Omics Integrator",
          icon = bsicons::bs_icon("diagram-3"),
          multi_omics_integrator_ui("multi_omics_integrator")
        )  
      ),

      bslib::nav_menu(
        "PTM",
        value = "PTM / PSM",
        icon = bsicons::bs_icon("layers"),
        bslib::nav_panel(
          "PTM",
          value = "PTM",
          icon = bsicons::bs_icon("layers"),
          PTM_ui("PTM")
        ),
        bslib::nav_panel(
          "PSM Explorer",
          value = "psm_explorer",
          icon = bsicons::bs_icon("activity"),
          psm_explorer_ui("psm_explorer")
        )
      ),

      bslib::nav_menu(
        "Toolkits",
        icon = bsicons::bs_icon("tools"),
        bslib::nav_panel("Results & candidates", .pv_transfer_ui("transfer")),
        bslib::nav_panel("Protein Workbench", value = "candidate_protein",
                         icon = bsicons::bs_icon("collection"), protein_workbench_ui("protein_workbench")),
        bslib::nav_panel("Protein Extract", icon = bsicons::bs_icon("file-earmark-medical"), protein_extract_ui("protein_extract")),
        bslib::nav_panel("Subcellular localization", icon = bsicons::bs_icon("geo-alt"), subcellular_localization_ui("subcellular_localization")),
        bslib::nav_panel("Background Make", icon = bsicons::bs_icon("collection"), background_make_ui("background_make")),
        bslib::nav_panel("Protein Links", icon = bsicons::bs_icon("link-45deg"), protein_links_ui("prot_links")),
        bslib::nav_panel("Protein Structure", icon = bsicons::bs_icon("diagram-3"), protein_structure_ui("protein_structure")),
        bslib::nav_panel("Boxplot", icon = bsicons::bs_icon("box"), boxplot_module_ui("box1")),
        bslib::nav_panel("swissmodel", icon = bsicons::bs_icon("bezier"), swissmodel_ui("swissmodel")),
        bslib::nav_panel(
          "STRINGdb PPI",
          icon = bsicons::bs_icon("diagram-3"),
          stringdb_ppi_ui("stringdb_ppi")
        ),
        bslib::nav_panel(
          "Stacked Column Diagram",
          icon = bsicons::bs_icon("bar-chart-steps"),
          stacked_column_chart_ui("stacked_column_chart")
        ),
        bslib::nav_panel("Correlation chord", icon = bsicons::bs_icon("circle"), correlation_chord_ui("correlation_chord")),
        bslib::nav_panel("Transcriptome Analysis", icon = bsicons::bs_icon("bar-chart-line"), DEG_ui("DEG")),
        bslib::nav_panel(
          "Release data",
          icon = bsicons::bs_icon("folder2-open"),
          shiny::h4("Current project"),
          shiny::downloadButton("project_files-tables_zip","Download results and figures"),
          shiny::downloadButton("project_files-download_rds","Dataset RDS"),
          shiny::downloadButton("project_files-download_report","Analysis report"),
          shiny::downloadButton("project_files-download_bundle","Project archive"),
          shiny::hr(),release_data_ui("release_data1")
        )
      ),

      help_ui()
    )
  )
}
