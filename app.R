###############################################################################
#                                                                             #
#           MetaOmixTools: suite of applications designed to integrate        #
#           and analyze omics data.                                           #
#             - MetaRank: Meta-analysis of ranked gene lists                  #
#             - MetaEnrich: Functional enrichment analysis                    #
#                                                                             #
#           Authors:                                                          #
#             - Maksym Kupchyk Tiurin,                                        #
#             - Francisco Javier Cordero Felipe,                              #
#             - Francisco García García (Supervisor),                         #
#             - Rubén Grillo Risco                                            #
#                                                                             #
###############################################################################

#-------------------------------------------------------------------------------
# Loading of the required dependencies 
#-------------------------------------------------------------------------------

library(shiny)                  # Main framework for building interactive web applications.
library(shinycssloaders)        # Adds loading animations (spinners) to outputs while calculating.
library(shinyWidgets)           # Provides advanced and custom input controls/UI components.
library(shinyBS)                # Adds extra Bootstrap components (tooltips, popovers, modals).
library(shinyjs)                # Enables common JavaScript operations from R (hide, show, reset).
library(bslib)                  # Tools for customizing the visual theme (Bootstrap versions, colors).
library(dplyr)                  # Fundamental tool for data manipulation and transformation (data frames).
library(DT)                     # Creates interactive data tables with search, sort, and pagination.
library(ggplot2)                # Standard system for declaratively creating high-quality static graphics.
library(processx)               # Allows running system processes in the background.
library(plotly)                 # Converts static graphs (ggplot2) into interactive ones (zoom, hover).
library(R.utils)                # diverse utility functions (file handling, paths, arguments).
library(markdown)               # Renders text written in Markdown format into HTML within the app.
library(jsonlite)               # JSON serialisation for the parameter export/import feature.
library(digest)                 # SHA-256 hashes of uploaded files for reproducibility metadata.
library(base64enc)              # Embeds PNGs as base64 inside self-contained HTML reports.

#------------------------------------------------------------------------------- 
# Load Modules
#-------------------------------------------------------------------------------

options(shiny.maxRequestSize = 30 * 1024^2)

# Shared helpers must be sourced BEFORE the modules that use them
source("./modules/shared/download_helpers.R")
source("./modules/shared/params_helpers.R")
source("./modules/shared/report_helpers.R")

source("./modules/metaenrichgo/mod_metaenrichgo.R")
source("./modules/metarank/mod_metarank.R")

#------------------------------------------------------------------------------
# Define the main UI of the application
#------------------------------------------------------------------------------

ui <- tagList(
  useShinyjs(),
  
  # --- HEAD: CSS, JS, Fuentes y GLightbox ---
  tags$head(
    includeCSS("www/style.css"),
    
    # Iconos de correo y GitHub posicionados en la esquina derecha del navbar
    # Usamos CSS + HTML puro sin tocar la estructura de page_navbar
    tags$style(HTML("
      .mot-navbar-icons {
        position: fixed;
        top: 0;
        right: 12px;
        height: 50px;
        display: flex;
        align-items: center;
        gap: 4px;
        z-index: 9999;
      }
      .mot-navbar-icons a {
        color: rgba(255,255,255,0.75);
        font-size: 1.1rem;
        padding: 6px 9px;
        border-radius: 4px;
        text-decoration: none;
        transition: color 0.15s;
      }
      .mot-navbar-icons a:hover {
        color: #ffffff;
        background: rgba(255,255,255,0.1);
      }
    ")),
    tags$div(
      class = "mot-navbar-icons",
      tags$a(
        href    = "#",
        title   = "Contact",
        onclick = "
          /* Find and click the Contact tab link directly via Bootstrap tab API */
          var links = document.querySelectorAll('a[data-value=\"Contact\"], a[data-bs-target*=\"Contact\"]');
          if (links.length > 0) { links[0].click(); }
          else {
            /* Fallback: trigger Shiny navigation */
            Shiny.setInputValue('nav_goto', 'Contact', {priority: 'event'});
          }
          /* Close any open Bootstrap dropdown immediately */
          document.querySelectorAll('.dropdown-menu.show').forEach(function(m) {
            m.classList.remove('show');
          });
          document.querySelectorAll('.dropdown-toggle.show, .nav-link.dropdown-toggle[aria-expanded=\"true\"]').forEach(function(t) {
            t.classList.remove('show');
            t.setAttribute('aria-expanded', 'false');
          });
          return false;
        ",
        tags$i(class = "fa fa-envelope")
      ),
      tags$a(
        href   = "https://github.com/EMEKATE00/MetaOmixTools.git",
        title  = "GitHub",
        target = "_blank",
        tags$i(class = "fa fa-github")
      )
    ),
    
    # Google Font (Lato)
    tags$link(rel = "preconnect", href = "https://fonts.googleapis.com"),
    tags$link(rel = "preconnect", href = "https://fonts.gstatic.com", crossorigin = "anonymous"),
    tags$link(href = "https://fonts.googleapis.com/css2?family=Lato:wght@300;400;700&display=swap", rel = "stylesheet"),
    
    # CSS de GLightbox (PARA LA GALERÍA)
    tags$link(rel = "stylesheet", href = "https://cdn.jsdelivr.net/npm/glightbox/dist/css/glightbox.min.css"),
    
    # --- ESTILOS CSS ---
    tags$style(HTML("
      :root {
        --primary-color: #34495e;
        --primary-hover: #4a657a; 
        --footer-bg: #2c3e50; 
        --footer-text: #ecf0f1; 
        --bg-white: #ffffff;
        --bg-light: #f8f9fa;
        --text-dark: #333;
        --text-light: #777;
        --shadow-sm: 0 4px 12px rgba(0,0,0,0.05);
        --shadow-md: 0 6px 20px rgba(0,0,0,0.1);
        --icon-size: 100px;
      }

      html, body {
        font-family: 'Lato', sans-serif;
        font-size: 16px;
        scroll-behavior: smooth;
        margin: 0;
        padding: 0;
        height: 100%;
        overflow-x: hidden;
      }
      
      body {
        display: flex;
        flex-direction: column;
        min-height: 100vh;
      }
      .shiny-html-output { 
         /* This targets the main div(style='display: flex...') */
         flex-grow: 1;
         display: flex; /* Make sure it's a flex container */
         flex-direction: column; /* Aligned to match its internal style */
      }

      /* 1. Sección de Bienvenida */
      .welcome-section {
        padding: 3rem 2rem; 
        text-align: center;
        background-color: var(--bg-light);
        border-bottom: 1px solid #dee2e6;
      }
      .welcome-section h1 {
        color: var(--primary-color);
        font-weight: 700;
        font-size: 2.5rem; 
        margin-bottom: 0.5rem;
      }
      .welcome-section p.subtitle {
        font-size: 1.15rem; 
        color: var(--text-light);
        font-weight: 300;
        max-width: 700px;
        margin: 0 auto;
      }

      /* 2. Sección de Contenido Principal (Descripción + Herramientas) */
      .main-content-section {
        padding: 2.5rem 1rem; 
        background-color: var(--bg-white);
      }
      
      /* Tarjeta de Descripción */
      .description-card {
        border: 1px solid #dee2e6;
        box-shadow: none;
        border-radius: 8px;
        display: flex;
        flex-direction: column;
        height: 100%; 
      }
      .description-card .card-header {
        background-color: var(--primary-color);
        color: white;
        font-weight: 600;
        font-size: 1.1rem;
        border-top-left-radius: 8px;
        border-top-right-radius: 8px;
        text-align: center; 
      }
      .description-card .card-body {
        font-size: 0.95rem;
        line-height: 1.7;
        text-align: justify; 
        flex-grow: 1; 
        padding: 1.5rem; 
      }
      
      /* Contenedor para las tarjetas de herramientas apiladas */
      .stacked-tools-container {
        display: flex;
        flex-direction: column;
        height: 100%; 
        justify-content: center; 
        gap: 1.5rem; 
      }
      
      /* Tarjeta de Herramienta (Layout: Icon - Name - Button) */
      .tool-card-stacked {
        min-height: calc(var(--icon-size) + 2rem); 
        border: 0;
        box-shadow: var(--shadow-md); 
        border-radius: 10px;
        transition: all 0.3s ease;
        background-color: var(--bg-white);
        overflow: hidden; 

        display: flex;
        flex-direction: row; 
        align-items: center; 
        padding: 1rem;
        gap: 1.5rem;
      }
      .tool-card-stacked:hover {
        transform: scale(1.02);
        box-shadow: 0 8px 24px rgba(0,0,0,0.15);
      }
      
      /* Contenedor del icono redondo */
      .tool-card-stacked .card-img-container {
        flex: 0 0 var(--icon-size); 
        height: var(--icon-size);   
        border-radius: 10%;      
        overflow: hidden;         
        background-color: transparent; 
        margin: 0; 
      }
      
      .tool-card-stacked .card-img-container img {
        width: 100%;
        height: 100%;
        object-fit: contain; 
      }
      
      /* Cuerpo de la tarjeta (Nombre + Botón) */
      .tool-card-stacked .card-body {
        flex-grow: 1;   
        flex-shrink: 1; 
        min-width: 0;   
        padding: 0;     
        text-align: left;
      }
      .tool-card-stacked .card-title {
        font-weight: 700;
        font-size: 1.4rem; 
        color: var(--primary-color);
        white-space: normal;
        overflow-wrap: break-word; 
        margin: 0; 
      }
      .btn-tool-launch {
        background-color: var(--primary-color);
        color: white;
        font-weight: 600;
        text-transform: uppercase;
        letter-spacing: 0.5px;
        border-radius: 50px;
        padding: 6px 18px; 
        font-size: 0.85rem; 
        border: 0;
        transition: all 0.3s ease;
        white-space: nowrap; 
        flex-shrink: 0; 
      }
      .btn-tool-launch:hover {
        background-color: var(--primary-hover);
      }

      .clickable-tool-card {
        cursor: pointer;
      }
      
      /* 3. Sección de Footer (Centrado) */
      .footer-section {
        padding: 1.5rem 1rem; 
        background-color: var(--footer-bg);
        color: var(--footer-text);
        width: 100%; 
        box-sizing: border-box; 
        margin-top: 0px; 
        display: flex; 
        justify-content: center;
      }
      .footer-content {
        width: 100%;
        max-width: 1140px; 
        display: flex;
        flex-wrap: wrap; 
        justify-content: space-between; 
        align-items: center;
        gap: 1rem;
      }
      .footer-left {
        font-size: 0.85rem;
        font-weight: 300;
        line-height: 1.5;
        text-align: left;
        flex-basis: 60%; 
        flex-grow: 1;
      }
      .footer-right {
        display: flex;
        align-items: center;
        gap: 10px; 
        text-align: right;
        font-size: 0.85rem;
        font-weight: 300;
        flex-basis: 35%; 
        flex-grow: 1;
        justify-content: flex-end; 
      }
      .footer-right .logo-container {
         background-color: var(--bg-white); 
         padding: 5px 8px; 
         border-radius: 4px; 
         display: inline-flex; 
         # align-items: center;
      }
      .footer-right img {
        height: 35px; 
        display: block; 
      }
      
      .navbar-toggler-icon {
        filter: invert(1) brightness(2);
      }
      .navbar-toggler {
         border-color: rgba(255,255,255,0.2) !important;
      }

      .navbar-page {
        flex-grow: 1;
        display: flex;
        flex-direction: column;
        min-height: 0; 
      }
      
      .navbar-page .tab-content {
        flex-grow: 1;
        min-height: 0; 
      }

      .navbar-page .tab-content > .tab-pane {
        height: auto;
        min-height: initial;
      }
      
      .navbar-page .tab-content > .tab-pane:has(.mot-fill-panel) {
        min-height: 0;
        padding: 1rem 0; 
      }
      
      .mot-fill-panel {
        height: calc(100vh - 80px); 
        margin: 0 auto;  
        width: 98%;     
        border-radius: 8px;        
        display: flex;
        flex-direction: column;
        overflow: hidden; 
      }
      
      .mot-fill-panel > * {
        flex-grow: 1;
        min-height: 0;
        overflow-y: hidden; 
      }

      @media (max-width: 992px) {
        
        html, body {
          height: auto !important;
          overflow-x: hidden;
          overflow-y: auto !important;
        }

        .mot-fill-panel {
          height: auto !important;
          max-height: none !important;
          display: block !important;
          overflow: visible !important;
          margin-bottom: 2rem;
        }

        .mot-fill-panel > * {
          height: auto !important;
          overflow-y: visible !important;
        }

        .bslib-page-sidebar {
           height: auto !important;
           min-height: 100vh !important; 
        }
        
        .bslib-page-sidebar > .main {
           overflow: visible !important;
           height: auto !important;
        }
        
        .bslib-sidebar-layout > .sidebar-toggle {
           z-index: 1000; /* Por encima de otros elementos */
        }}

    ")), # Fin de tags$style
    
    # --- SCRIPTS JS (CON GLIGHTBOX) ---
    tags$script(src = "https://cdn.jsdelivr.net/npm/glightbox/dist/js/glightbox.min.js"),
    tags$script(HTML("
      // Función para navegar a paneles desde botones
      function navigateToPanel(panel) {
        Shiny.setInputValue('navigateToPanel', panel, {priority: 'event'});
      }
      
      // Inicializador de GLightbox (para la Galería)
      // Se asegura de que se reinicie si las pestañas de Shiny interfieren
      document.addEventListener('DOMContentLoaded', function() {
        const lightbox = GLightbox({ selector: '.glightbox' });
        
        // Añadir un listener para clics en la navbar que puedan cambiar la pestaña
        // y necesitar reinicializar GLightbox
        document.querySelector('.navbar').addEventListener('click', function() {
           // Pequeña espera para que Shiny actualice el DOM
           setTimeout(() => {
              lightbox.reload();
           }, 200);
        });

        // Observador por si el contenido de la galería se carga dinámicamente
        const observer = new MutationObserver(function(mutations) {
            mutations.forEach(function(mutation) {
                if (mutation.type === 'childList') {
                    lightbox.reload();
                }
            });
        });
        
        const galleryElement = document.getElementById('instructions_nav_gallery');
        if (galleryElement) {
            observer.observe(galleryElement, { childList: true, subtree: true });
        }
      });
    "))
  ), # Fin de tags$head
  
  # --- Resto de la UI ---
  div(style="display: flex; flex-direction: column; min-height: 100vh;", 
      page_navbar(
        title = "MetaOmixTools",
        id = "mot_navbar",
        position = "fixed-top",
        bg = "#34495e",          
        inverse = TRUE, 
        
        # --- Panel "Home" ---
        nav_panel(
          title = "Home", br(),
          
          # --- 1. Sección de Bienvenida ---
          div(
            class = "welcome-section",
            h1("Welcome to MetaOmixTools"),
            p(class = "subtitle",
              "A modern suite for integrative meta-omics analysis combining gene ranking and functional enrichment.")
          ), # Fin div (welcome-section)
          
          # --- 2. Sección de Contenido Principal ---
          div(
            class = "main-content-section container", 
            bslib::layout_columns(
              col_widths = c(7, 5), 
              
              # Columna Izquierda: Descripción
              bslib::card(
                class = "description-card",
                bslib::card_header("Suite Description"),
                bslib::card_body(
                  p(style = "text-align:justify;",
                    "MetaOmixTools is a bioinformatics suite designed for the integration and meta-analysis of omics data. The suite is composed of two main tools: ", tags$strong("MetaRank"), " and ", tags$strong("MetaEnrich"), ".",
                    br(), br(),
                    tags$strong("MetaRank"), " specialises in the meta-analysis of pre-ranked (classified) gene lists. It accepts multiple studies (weighted or unweighted) and uses methods such as RankProd or RRA to generate a consensus gene ranking. Optionally, it performs an enrichment analysis of the top genes from the final consensus.",
                    br(), br(),
                    tags$strong("MetaEnrich"), " performs a meta-analysis at the functional enrichment level. It takes one or multiple unranked gene lists, performs an overrepresentation analysis (ORA) on each of them, allowing the use of known databases such as GO, KEGG, Reactome, as well as custom annotations, and then combines the p-values (e.g., Fisher's method) to identify consensus functional terms enriched across all studies."
                  )
                )
              ),
              
              # Columna Derecha: Herramientas Apiladas
              div(class = "stacked-tools-container",
                  
                  # Tarjeta MetaRank
                  tags$div(class = "clickable-tool-card",
                           onclick = "navigateToPanel('MetaRank')",
                           
                           div(class = "tool-card-stacked", 
                               
                               # Hijo 1: Contenedor de Imagen
                               div(class = "card-img-container",
                                   tags$img(src = "images/1.png", alt = "MetaRank Visual")),
                               
                               # Hijo 2: Contenedor de Texto
                               div(class = "card-body", 
                                   h3(class = "card-title", "MetaRank")))),
                  
                  # Tarjeta MetaEnrichGO (Ahora toda la tarjeta es clicable)
                  tags$div(class = "clickable-tool-card",
                           onclick = "navigateToPanel('MetaEnrich')",
                           
                           div(class = "tool-card-stacked",
                               
                               # Hijo 1: Contenedor de Imagen
                               div(class = "card-img-container",
                                   tags$img(src = "images/2.png", alt = "MetaEnrich Visual")),
                               
                               # Hijo 2: Contenedor de Texto
                               div(class = "card-body", # Usamos un DIV simple
                                   h3(class = "card-title", "MetaEnrich"))))
                  
              ) # Fin stacked-tools-container
            ) # Fin layout_columns
          ), # Fin main-content-section
          
          tags$div(style = "height: -200px;"),
          
        ), # Fin nav_panel("Home")
        
        
        # --- Pestañas de las herramientas ---
        tabPanel("MetaRank", tags$div(style = "height: 60px;"),
                 div(class = "mot-fill-panel", 
                     mod_metaRank_ui("metarank1"))),
        
        tabPanel("MetaEnrich", tags$div(style = "height: 60px;"),
                 div(class = "mot-fill-panel",
                     mod_metaEnrichGO_ui("mega1"))),
        
        # --- User Guide como pestaña independiente ---
        tabPanel("User Guide", tags$div(style = "height: 25px;"),
                 navlistPanel(
                   id    = ("instructions_nav"),  
                   widths = c(3, 9),   
                   "User Guide",
                   br(),
                   tabPanel(title = "Overview",
                            tags$iframe(
                              src    = "overview_readme.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")),
                   
                   tabPanel(title = "MetaRank",
                            tags$iframe(
                              src    = "metarank_readme.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")),
                   
                   tabPanel(title = "MetaRank Example Usage",
                            tags$iframe(
                              src    = "metarank_example.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")),
                   
                   tabPanel(title = "MetaEnrich",
                            tags$iframe(
                              src    = "metaenrichgo_readme.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")),
                   tabPanel(title = "MetaEnrich Example Usage",
                            tags$iframe(
                              src    = "metaenrichgo_example.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")),
                   tabPanel(title = "Benchmarking",
                            tags$iframe(
                              src    = "benchmarking.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")))),
        
        # --- Menú "About" ---
        navbarMenu("About",
                   tabPanel("FAQ", tags$div(style = "height: 25px;"),
                            tags$iframe(
                              src    = "FAQ_readme.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")),
                   
                   # --- PESTAÑA GALLERY ---
                   tabPanel("Gallery", tags$div(style = "height: 25px;"),
                            navlistPanel(
                              id = "instructions_nav_gallery",
                              widths = c(3, 9),
                              "Gallery Sections",
                              br(),
                              tabPanel(title = "Overview",
                                       fluidRow(column(6, tags$a(href = "images/metaomixtools_overview.png", 
                                                                 class = "glightbox", 
                                                                 `data-gallery` = "gallery-overview",
                                                                 tags$img(src = "images/metaomixtools_overview.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                       tags$p("General overview of the MetaOmixTools suite.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                                column(6,tags$a(
                                                  href = "images/metaomixtools_apps.png", 
                                                  class = "glightbox", 
                                                  `data-gallery` = "gallery-overview",
                                                  tags$img(src = "images/metaomixtools_apps.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                  tags$p("This section indicates the year of creation and the responsible entity, along with an image that redirects to the official website of that organisation.", style = "text-align: center; font-style: italic; margin-top: 5px;")))),
                              
                              tabPanel(title = "MetaRank",
                                       fluidRow(
                                         column(6, tags$a(
                                           href = "images/metarank_overview.png",
                                           class = "glightbox", 
                                           `data-gallery` = "gallery-metarank",
                                           tags$img(
                                             src = "images/metarank_overview.png", 
                                             width = "100%", 
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 250px; object-fit: contain; background-color: white; display: block; margin: auto;")),
                                           tags$p("General overview of MetaRank module.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         
                                         column(6, tags$a(
                                           href = "images/metarank_rankprod_input.png",
                                           class = "glightbox",
                                           `data-gallery` = "gallery-metarank",
                                           tags$img(
                                             src = "images/metarank_rankprod_input.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 250px; object-fit: contain; background-color: white; display: block; margin: auto;")),
                                           tags$p("RankProd input panel.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(
                                           href = "images/metarank_rra_input.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_rra_input.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("Input interface for RRA analysis.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         
                                         column(6, tags$a(
                                           href = "images/metarank_rankprod_info.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_rankprod_info.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("Information box for RankProd mode.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(
                                           href = "images/metarank_rra_info.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_rra_info.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("Information box for RRA mode.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         
                                         column(6, tags$a(
                                           href = "images/metarank_rankprod_parameters.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_rankprod_parameters.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("RankProd parameter settings.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(
                                           href = "images/metarank_rra_parameters.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_rra_parameters.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("RRA parameter settings.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(
                                           href = "images/metarank_rankprod_origin.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_rankprod_origin.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("Group origin definition for RankProd.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(
                                           href = "images/metarank_enrich.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_enrich.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("Enrichment options after ranking.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(
                                           href = "images/metarank_data_1.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                           tags$img(src = "images/metarank_data_1.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                           tags$p("Example data configuration (1).", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_data_2.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_data_2.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Example data configuration (2).", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/metarank_data_3.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_data_3.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Example data configuration (3).", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_data_4.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_data_4.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Example data configuration (4).", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/metarank_data_5.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_data_5.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Example data configuration (5).", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_error_1.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_1.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 1.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/metarank_error_2.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_2.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 2.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_error_3.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_3.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 3.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/metarank_error_4.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_4.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 4.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_error_5.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_5.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 5.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/metarank_error_6.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_6.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 6.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_error_7.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_7.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 7.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/metarank_error_8.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_8.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 8.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_error_9.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_error_9.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Error example 9.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/metarank_workflow.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_workflow.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("MetaRank full workflow.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/metarank_upsetplot.jpg", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/metarank_upsetplot.jpg", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("UpSet plot of example dataset.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/example2_metarank_upset.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/example2_metarank_upset.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("UpSet plot in Example 2.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/example1_metarank_heatmap.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/example1_metarank_heatmap.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Heatmap from Example 1.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/example2_metarank_heatmap.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/example2_metarank_heatmap.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Heatmap from Example 2.", style = "text-align: center; font-style: italic; margin-top: 5px;"))),
                                       
                                       fluidRow(
                                         column(6, tags$a(href = "images/example3_metarank_enrich.png", class = "glightbox", `data-gallery` = "gallery-metarank",
                                                          tags$img(src = "images/example3_metarank_enrich.png", width = "100%", style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Enrichment plot from Example 3.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                         column(6, tags$a(href = "images/example2_metarank_enrich.png", class = "glightbox", `data-gallery` = "gallery-metarank", tags$img(src = "images/example2_metarank_enrich.png", 
                                                                                                                                                                           width = "100%", 
                                                                                                                                                                           style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                                tags$p("Enrichment plot from Example 2.", style = "text-align: center; font-style: italic; margin-top: 5px;")))),
                              
                              # --- CONTENIDO DE METAENRICHGO RESTAURADO ---
                              tabPanel(
                                title = "MetaEnrich",
                                fluidRow(
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_overview.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_overview.png", 
                                             width = "100%", 
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("General overview of MetaEnrich.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_input.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_input.png", 
                                             width = "100%", 
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Input via file upload or text paste.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_i.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_i.png",
                                             width = "100%", 
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Contextual information menu (i).", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_parameters.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_parameters.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Functional analysis parameters.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_resultstable.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_resultstable.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Combined results table.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_dot.jpg",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_dot.jpg",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Dotplot of enriched GO terms.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_bar.jpg",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_bar.jpg",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Barplot of enriched GO terms.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_workflow.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_workflow.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Workflow diagram of the analysis.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_file_error.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_file_error.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Input file format error.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_paste_error.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_paste_error.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Text paste input error.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_organism_error.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_organism_error.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Organism selection error.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_geneid_error.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_geneid_error.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Gene identifier error.", style = "text-align: center; font-style: italic; margin-top: 5px;")),
                                  
                                  column(6, tags$a(
                                    href = "images/metaenrichgo_noinfo_error.png",
                                    class = "glightbox",
                                    `data-gallery` = "gallery-metaenrichgo",
                                    tags$img(src = "images/metaenrichgo_noinfo_error.png",
                                             width = "100%",
                                             style = "border: 1px solid #ccc; border-radius: 8px; height: 400px; object-fit: contain; background: white;")),
                                    tags$p("Error: no functional information available.", style = "text-align: center; font-style: italic; margin-top: 5px;")))))),
                   
                   
                   
                   
                   # --- PESTAÑA CONTACT ---
                   tabPanel("Contact", tags$div(style = "height: 25px;"),
                            tags$iframe(
                              src    = "contact.html",
                              width  = "100%", 
                              height = "900px",
                              style  = "border:none;")),
                   
                   tabPanel("GitHub", tags$div(style = "height: 25px;"),
                            tags$div(style = "padding: 25px; font-family: 'Segoe UI', sans-serif; line-height: 1.7; max-width: 900px; margin: auto;",
                                     
                                     tags$h3("MetaOmixTools Suite & Individual Tools", style = "margin-bottom: 20px;"),
                                     
                                     tags$h4("Online Tools", style = "margin-top: 30px;"),
                                     tags$p("You can launch each application individually:"),
                                     tags$ul(
                                       tags$li(
                                         tags$b("MetaOmixTools Suite: "),
                                         tags$a(href = "https://maksymkupchyktiurin00.shinyapps.io/MetaOmixTools/", 
                                                "Launch App", target = "_blank", style = "color: #007ACC; text-decoration: none;")),
                                       tags$li(
                                         tags$b("MetaRank: "),
                                         tags$a(href = "https://maksymkupchyktiurin00.shinyapps.io/MetaRank/", 
                                                "Launch App", target = "_blank", style = "color: #007ACC; text-decoration: none;")),
                                       tags$li(
                                         tags$b("MetaEnrich: "),
                                         tags$a(href = "https://maksymkupchyktiurin00.shinyapps.io/MetaEnrichGO/", 
                                                "Launch App", target = "_blank", style = "color: #007ACC; text-decoration: none;"))),
                                     
                                     
                                     tags$h4("GitHub Repositories", style = "margin-top: 30px;"),
                                     tags$p("All apps are open-source and available on GitHub:"),
                                     tags$ul(
                                       tags$li(tags$b("MetaOmixTools Suite: "), 
                                               tags$a(href = "https://github.com/EMEKATE00/MetaOmixTools.git", 
                                                      "GitHub Repo", target = "_blank")),
                                       tags$li(tags$b("MetaRank: "), 
                                               tags$a(href = "https://github.com/EMEKATE00/MetaRank.git", 
                                                      "GitHub Repo", target = "_blank")),
                                       tags$li(tags$b("MetaEnrich: "), 
                                               tags$a(href = "https://github.com/EMEKATE00/MetaEnrichGO.git", 
                                                      "GitHub Repo", target = "_blank"))),
                                     
                                     
                                     tags$h4("Suite Architecture", style = "margin-top: 30px;"),
                                     tags$p("The suite is built using modular Shiny components. Each tool is encapsulated as a reusable module that can be independently loaded, improving maintainability, flexibility, and integration into larger workflows."),
                                     
                                     tags$h4("Web Tool Design Principles", style = "margin-top: 30px;"),
                                     tags$p("The development of MetaOmixTools adheres to best practices in web-based scientific tools:"),
                                     tags$ul(
                                       tags$li(tags$b("Reproducibility:"), " All steps and computations are transparent and traceable."),
                                       tags$li(tags$b("Modularity:"), " Tools are implemented as independent Shiny modules."),
                                       tags$li(tags$b("Clarity:"), " The UI is designed to be minimalistic, responsive, and intuitive."),
                                       tags$li(tags$b("Accessibility:"), " No installation required. Hosted online for direct usage."),
                                       tags$li( tags$b("Maintainability:"), " Clear file structure and logical code separation for ease of updates."),
                                       tags$li(tags$b("Documentation:"), " Every module and function is documented for both users and developers.")),
                                     
                                     tags$div(style = "margin-top: 40px;",
                                              tags$a(href = "https://github.com/EMEKATE00/MetaOmixTools.git", target = "_blank",
                                                     class = "btn btn-primary", 
                                                     style = "color: white; background-color: #24292e; border: none; padding: 10px 18px; font-size: 16px; border-radius: 6px;",
                                                     shiny::icon("github"), " View Suite on GitHub")
                                     )))
        ) # Fin tabPanel Gallery
      ), # Fin NavbarMenu About
      
  ), # Fin de page_navbar
  
  
  # --- FOOTER ---
  div(class = "footer-section",
      div(class = "footer-content", 
          div(class = "footer-left",
              HTML("&copy; Copyright ") , paste(format(Sys.Date(), "%Y")), HTML(", MetaOmixTools."), br(), 
              "A modern suite for integrative meta-omics analysis combining gene ranking and functional enrichment."),
          div(class = "footer-right",
              span("Developed by The Centro de Investigación Príncipe Felipe (CIPF)"),
              div(class="logo-container", 
                  tags$a(href = "https://www.cipf.es/", target = "_blank",
                         tags$img(src = "images/5.png", alt = "CIPF Logo"))))) 
      
  ) # Fin footer-section
) # Fin div contenedor principal flex



#------------------------------------------------------------------------------
# Define the server logic
#------------------------------------------------------------------------------

server <- function(input, output, session) {
  
  mod_metaRank_server("metarank1")
  mod_metaEnrichGO_server("mega1")
  
  observeEvent(input$navigateToPanel, {
    req(input$navigateToPanel)
    updateNavbarPage(session, "mot_navbar", selected = input$navigateToPanel)
  })
  
  # Icono de correo en el navbar → navega a la pestaña Contact dentro de About
  observeEvent(input$nav_goto, {
    req(input$nav_goto)
    updateNavbarPage(session, "mot_navbar", selected = input$nav_goto)
  })
  
}

#------------------------------------------------------------------------------
# Launch the Shiny application
#------------------------------------------------------------------------------

shinyApp(ui = ui, server = server)