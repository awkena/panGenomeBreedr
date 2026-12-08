#' The application User-Interface
#'
#' @param request Internal parameter for `{shiny}`.
#'     DO NOT REMOVE.
#' @import shiny
#' @importFrom bslib bs_theme nav_panel nav_item card card_header card_footer navset_card_pill layout_column_wrap
#' @noRd
app_ui <- function(request) {
  tagList(
    # Leave this function for adding external resources
    golem_add_external_resources(),

    # Floating card CSS
    tags$head(
      tags$style(HTML(
        "
    /* The transition makes the movement smooth */
    .feature-card {
      transition: transform 0.3s ease-in-out, box-shadow 0.3s ease-in-out !important;
      cursor: pointer;
    }

    /* This creates the floating/lift effect */
    .feature-card:hover {
      transform: translateY(-10px);
      box-shadow: 0 10px 20px rgba(0,0,0,0.15) !important;
      border-color: #10b981 !important; /* Optional: highlight border on hover */
    }

    /* Placeholder messages on tables (htmlwidgets such as DT).
       htmlwidgets draws them as an absolute overlay sized from the table's
       width. In a tab that is not open yet that width is 0, so the text first
       shows one letter per line, then snaps into place. Show the message in
       the normal flow instead, and collapse the empty table while it is up
       (height, not display, so htmlwidgets can still restore it). */
    .html-widget-output + .htmlwidgets-error {
      position: static !important;
      max-width: none !important;
      height: auto !important;
    }
    .html-widget-output:has(+ .htmlwidgets-error) {
      flex: 0 0 0 !important;
      height: 0 !important;
      min-height: 0 !important;
      overflow: hidden !important;
    }
  "
      ))
    ),
    # Your application UI logic
    shinybusy::add_busy_bar(color = "#7f8c8d", height = "10px"),
    navbarPage(
      collapsible = TRUE,
      theme = bslib::bs_theme(
        version = 5,
        bootswatch = "flatly",
        primary = "#1e3a5f",
        success = "#27AE60",
        info = "#3498DB",
        warning = "#F39C12",
        danger = "#E74C3C"
        # primary = "#145214"  ,#"#228B22", # "#2E8B57",
        # success = "#FF8A65"
      ),
      fluid = TRUE,
      title = "panGenomeBreedr",
      id = "nav_bar",
      header = tagList(
        tags$head(
          # Helper script for redirecting users to vignette to learn more
          tags$script(
            '
    Shiny.addCustomMessageHandler("open_link", function(message) {
    window.open(message.url, "_blank");
    });
    '
          ),
        )
      ),

      # Home Tab
      nav_panel(
        title = tagList(icon("home"), "Home"),
        value = "home",

        # Home page styles (step colours match the workflow figure)
        tags$style(HTML("
          .home-hero { background: #f4f6f8; border-bottom: 1px solid #e3e7eb; }
          .home-eyebrow { color: #27AE60; font-weight: 700; letter-spacing: .06em;
                          text-transform: uppercase; font-size: .8rem; }
          .home-title { color: #1e3a5f; font-weight: 700; line-height: 1.15; }
          .home-workflow { background: #fff; border-radius: 12px; padding: 10px;
                           box-shadow: 0 2px 14px rgba(0,0,0,.08); }
          .step-card { border: 1px solid #e3e7eb !important; border-top: 5px solid var(--step) !important;
                       border-radius: 10px; }
          .step-num { width: 34px; height: 34px; border-radius: 50%; background: var(--step);
                      color: #fff; font-weight: 700; display: flex; align-items: center;
                      justify-content: center; margin-bottom: .6rem; }
          .step-card h5 { color: var(--step-text); font-weight: 700; }
          .step-where { font-size: .8rem; color: #7b8794; }
          .step-where b { color: #2c3e50; }
          .step-open { color: var(--step-text) !important; font-weight: 700; padding: 0;
                       text-decoration: none; }
          .home-info { background: #f4f6f8; border-radius: 10px; padding: 1rem 1.1rem;
                       color: #5f6b76; font-size: .9rem; height: 100%; }
          .home-info b { display: block; color: #2c3e50; font-size: .95rem; margin-bottom: .2rem; }
        ")),

        # Hero: what panGB does, the two entry points, and the workflow figure
        tags$section(
          class = "home-hero px-4 px-lg-5 py-5",
          tags$div(
            class = "row g-5 align-items-center",
            tags$div(
              class = "col-lg-5",
              tags$div(class = "home-eyebrow", "Pangenome-enabled breeding \u00b7 crop-agnostic"),
              tags$h1(class = "home-title display-6 my-3", "From pangenome variants to breeding decisions"),
              tags$p(
                class = "lead text-muted mb-4",
                "Find putative causal variants, pick introgression lines to test them,
                design and validate KASP markers, and use them in your breeding program.
                No R code needed."
              ),
              actionButton(
                "btn_try_demo",
                "Try the demo",
                icon = icon("play"),
                class = "btn-success rounded-pill px-4 me-2"
              ),
              actionButton(
                "btn_read_guide",
                "Read the guide",
                icon = icon("book-open"),
                class = "btn-outline-primary rounded-pill px-4"
              ),
              tags$p(
                class = "small text-muted mt-3 mb-0",
                "The demo loads example KASP data into Marker Validation.",
                "Every tab also has a Load example data link."
              )
            ),
            tags$div(
              class = "col-lg-7",
              tags$img(
                src = "www/workflow_ui.png", # Path relative to inst/app/www
                alt = "panGB workflow: discover variants, select PCILs, design KASP markers, validate markers and support breeding decisions",
                class = "img-fluid home-workflow"
              )
            )
          )
        ),

        # Five step cards, one per workflow step; each opens its tab
        tags$section(
          class = "px-4 px-lg-5 pt-5 pb-2",
          tags$h3(class = "home-title mb-1", "Five steps, one workflow"),
          tags$p(class = "text-muted mb-4", "Start at any step. Each card opens the tab that does it."),
          bslib::layout_column_wrap(
            width = "210px",
            gap = "18px",
            home_step_card(1, "Discover variants", "#E8711C", "#C95F12",
                           "Query the variant database for a gene or region, filter by impact and allele frequency, and check LD.",
                           "Variant Discovery", "btn_variant_discovery"),
            home_step_card(2, "Select PCILs", "#C9A227", "#9A7910",
                           "Find introgression lines that carry your variant, and the closest lines without it, as test pairs.",
                           "Variant Discovery (PCIL Selection)", "btn_pcil"),
            home_step_card(3, "Design KASP markers", "#2F6AA3", "#24517D",
                           "Turn chosen variants into Intertek-ready assays with flanking sequence and alignment.",
                           "KASP Marker Design", "btn_kasp_marker"),
            home_step_card(4, "Validate markers", "#5B4B9A", "#463A78",
                           "Check call rates, cluster plots and whether controls of known genotype are called as expected.",
                           "KASP Marker Validation", "btn_marker_validation"),
            home_step_card(5, "Support decisions", "#27AE60", "#1E8449",
                           "Select lines in the foreground, test trait introgression and track background recovery (RPP).",
                           "Breeding Decision Support", "btn_introgression")
          )
        ),

        # Good to know
        tags$section(
          class = "px-4 px-lg-5 pt-4 pb-5",
          bslib::layout_column_wrap(
            width = "260px",
            gap = "18px",
            tags$div(class = "home-info", tags$b("Online or offline"),
                     "Use the hosted sorghum database, or a local copy in the same Parquet format for any crop."),
            tags$div(class = "home-info", tags$b("Bring your own files"),
                     "KASP plate results, Agriplex or DArTag genotypes, VCF and FASTA."),
            tags$div(class = "home-info", tags$b("Reproduce any result"),
                     "Each workflow tab can export the R script that recreates its results.")
          )
        ),

        # Footer Section
        tags$footer(
          class = "py-4 px-4 px-lg-5 border-top bg-light mt-auto d-flex flex-wrap justify-content-between gap-2",
          tags$span(
            class = "text-muted",
            style = "font-size: 0.85rem;",
            HTML("&copy; 2026 <strong>panGenomeBreedr</strong> &middot; "),
            "Israel Tawiah Tetteh \u00b7 Alexander Wireko Kena \u00b7 Clara Cruet Burgos \u00b7 Gaia Cortinovis \u00b7 Geoffrey Preston Morris"
          ),
          tags$span(
            style = "font-size: 0.85rem;",
            tags$a(href = "https://github.com/awkena/panGenomeBreedr", target = "_blank",
                   class = "fw-bold text-decoration-none me-3", "GitHub"),
            tags$a(href = "https://awkena.github.io/panGenomeBreedr/", target = "_blank",
                   class = "fw-bold text-decoration-none", "Documentation")
          )
        )
      ),

      bslib::nav_item(),
      bslib::nav_item(), # space home tab from the rest of the tab

      ## Variant Annotation Tab
      bslib::nav_panel(
        title = "Variant Discovery",
        icon = icon("magnifying-glass"),
        mod_variant_discovery_ui("variant_discovery_1")
      ),
      bslib::nav_item(),

      ## KASP Marker Design UI
      bslib::nav_panel(
        title = "KASP Marker Design",
        icon = icon("dna"),
        mod_kasp_marker_design_ui("kasp_marker_design_1")
      ),
      bslib::nav_item(), # space KASP marker design tab from the rest of the tab

      ## Marker validation tab with sub functionalities.
      bslib::nav_panel(
        title = "KASP Marker Validation",
        value = "kasp_validation",
        icon = icon("check-circle"),
        bslib::navset_card_pill(
          id = "marker_validation_tabs",

          # Read Kasp file Tab
          bslib::nav_panel(
            title = tags$strong("Upload Data"),
            value = "upload_data",
            icon = icon("file-import"),
            bslib::card(
              bslib::card_header(h5(tags$b("KASP Genotyping File"))),
              mod_mv_read_kasp_csv_ui("mv_read_kasp_csv_1")
            )
          ),

          # Tab for Kasp file Summary / Statistics
          bslib::nav_panel(
            title = tags$strong("Data Summary"),
            icon = icon("table"),
            tagList(
              bslib::card(
                bslib::card_header(h5(tags$b("Marker Call Rates"))),
                mod_mv_call_rate_ui("mv_call_rate_1") # call rate summary & plots
              ),
              bslib::card(
                bslib::card_header(h5(tags$b("Plate Statistics"))),
                mod_mv_nsamples_plate_ui("mv_nsamples_plate_1") # plate count
              ),
              bslib::card(
                bslib::card_header(h5(tags$b("Allele Call Summary"))),
                mod_mv_get_alleles_ui("mv_get_alleles_1") # allele info
              )
            )
          ),

          # Tab for color coding
          bslib::nav_panel(
            title = tags$strong("Color Code Calls"),
            icon = icon("palette"),
            bslib::card(
              bslib::card_header(h5(tags$b("Color Code Genotypes"))),
              mod_mv_kasp_color_ui("mv_kasp_color_1")
            )
          ),

          # Tab for QC plots
          bslib::nav_panel(
            title = tags$strong("QC Plots & Layout"),
            icon = icon("chart-bar"),
            bslib::card(
              bslib::card_header(h5(tags$b(
                "QC Plots, Predictions & Plate Layout"
              ))),
              mod_mv_kasp_qc_ggplot_ui("mv_kasp_qc_ggplot_1")
            )
          ),

          # Tab for Predictions & Plots
          bslib::nav_panel(
            title = tags$strong("Plate Prediction QC"),
            icon = icon("chart-line"),
            bslib::card(
              bslib::card_header(h5(tags$b("QC Prediction Summary & Plots"))),
              mod_mv_pred_sum_stat_ui("mv_pred_sum_stat_1")
            )
          )
        )
      ),
      bslib::nav_item(), # space marker validation tab from the rest of the tab

      ## Breeding Decision Support
      navbarMenu(
        title = "Breeding Decision Support",
        icon = icon("seedling"),

        # Tab for Trait Introgression Hypothesis Testing
        bslib::nav_panel(
          title = "Trait Introgression Hypothesis Testing",
          mod_ds_trait_introg_hypothesis_test_ui(
            "ds_trait_introg_hypothesis_test_1"
          )
        ),

        # Tab for MABC Decision support
        bslib::nav_panel(
          title = "Background Recovery",
          mod_ds_marker_ass_bac_ui("ds_marker_ass_bac_1")
        ),

        # Tab for Foreground Selection
        bslib::nav_panel(
          title = "Foreground Selection",
          mod_ds_foreground_select_ui("ds_foreground_select_1")
        )
      ),
      bslib::nav_spacer(), # Push power button to far rught

      bslib::nav_item(
        actionButton(
          inputId = "power_btn",
          label = NULL,
          icon = icon("power-off"),
          class = "btn-outline-danger border-0",
          style = "margin-top: 5px;" # Align with other nav items
        )
      )
    )
  )
}

#' Add external Resources to the Application
#'
#' This function is internally used to add external
#' resources inside the Shiny application.
#'
#' @import shiny
#' @importFrom golem add_resource_path activate_js favicon bundle_resources
#' @noRd
golem_add_external_resources <- function() {
  add_resource_path(
    "www",
    app_sys("app/www")
  )

  tags$head(
    favicon(),
    bundle_resources(
      path = app_sys("app/www"),
      app_title = "panGenomeBreedr"
    ),
    # Reload instead of grey scaale of death when app crashes.
    tags$script(HTML("
  $(document).on('shiny:disconnected', function(event) {
    // Instead of showing the grey screen, just reload the app
    location.reload();
  });
"))

    # Add here other external resources
    # for example, you can add shinyalert::useShinyalert()

  )

}
