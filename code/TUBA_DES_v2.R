# --- --- notes (future work) ---

# Future steps: Upload NLCD impervious surface and land cover type as a parquet file to HF
# Read in directly with VSIcurl
# Extract from buffer
# Upload chelsa bioclim mean annual temperature and precipitation clipped to the United States

# --- --- --- --- --- --- --- ---

# ---------- packages ----------
pkgs <- c(
  "shiny","bslib","leaflet","sf","dplyr","purrr","tidyr","stringr","glue",
  "tidycensus","tigris","units","terra","exactextractr","elevatr","FedData",
  "DT","climateR","tibble","readr"
)
new <- pkgs[!pkgs %in% installed.packages()[,"Package"]]
if (length(new)) install.packages(new, repos = "https://cloud.r-project.org")
invisible(lapply(pkgs, library, character.only = TRUE))
options(tigris_use_cache = TRUE)
sf::sf_use_s2(TRUE)

# ---------- helpers ----------
aw_sum <- function(source_sf, value_col, target_poly) {
  inter <- suppressWarnings(st_intersection(
    st_transform(source_sf, st_crs(target_poly)),
    st_make_valid(target_poly)
  ))
  if (nrow(inter) == 0) return(NA_real_)
  src_tr <- st_transform(source_sf, st_crs(inter))
  inter$w <- as.numeric(st_area(inter)) /
    as.numeric(st_area(src_tr[match(inter$GEOID, src_tr$GEOID),]))
  sum(inter[[value_col]] * inter$w, na.rm = TRUE)
}

find_state_county <- function(pt4326) {
  states <- tigris::states(year = 2023, cb = TRUE) |> st_as_sf() |> st_transform(st_crs(pt4326))
  st <- states[st_intersects(pt4326, states, sparse = FALSE)[1,],]
  if (nrow(st) == 0) return(NULL)
  counties <- tigris::counties(state = st$STATEFP, year = 2023, cb = TRUE) |>
    st_as_sf() |> st_transform(st_crs(pt4326))
  ct <- counties[st_intersects(pt4326, counties, sparse = FALSE)[1,],]
  if (nrow(ct) == 0) return(NULL)
  list(state_fp = st$STATEFP, state_name = st$NAME,
       county_fp = ct$COUNTYFP, county_name = ct$NAME)
}

find_block_group <- function(pt4326, state_fp, county_fp) {
  bgs <- tigris::block_groups(state = state_fp, county = county_fp, year = 2023, cb = FALSE) |>
    st_as_sf() |> st_transform(st_crs(pt4326))
  bg <- bgs[st_intersects(pt4326, bgs, sparse = FALSE)[1,],]
  if (nrow(bg) == 0) return(NULL)
  bg
}

# Robust TerraClimate getter: returns SpatRaster or NULL
get_tc_var <- function(aoi4326, var, start_d, end_d) {
  out <- tryCatch(
    climateR::getTerraClim(
      AOI = aoi4326, varname = var,
      startDate = start_d, endDate = end_d,
      verbose = FALSE, dryrun = FALSE
    ),
    error = function(e) NULL
  )
  if (is.null(out)) return(NULL)
  if (inherits(out, "SpatRaster")) return(out)
  if (is.list(out)) {
    if (inherits(out[[var]], "SpatRaster")) return(out[[var]])
    if (inherits(out[[1]], "SpatRaster"))   return(out[[1]])
  }
  if (inherits(out, "stars")) return(terra::rast(out))
  NULL
}

# NLCD 2021 via FedData; request in EPSG:5070 and retry once
get_nlcd_2021_clip <- function(buf4326) {
  buf5070 <- sf::st_transform(buf4326, 5070)
  read_once <- function() {
    r <- tryCatch(
      FedData::get_nlcd(
        template = buf5070, label = "nlcd2021", year = 2021, dataset = "landcover",
        extraction.dir = file.path(tempdir(), "FedData"), force.redo = FALSE
      ),
      error = function(e) NULL
    )
    if (is.null(r)) return(NULL)
    if (inherits(r, "SpatRaster")) return(r)
    tryCatch(terra::rast(r), error = function(e) NULL)
  }
  r <- read_once()
  if (is.null(r)) { Sys.sleep(1.2); r <- read_once() }
  r
}

nlcd_class_table <- function() {
  pal <- FedData::nlcd_colors()
  tibble::tibble(value = as.integer(names(pal)), label = unname(pal))
}

# ---------- UI (green/gray) ----------
theme <- bs_theme(
  version = 5,
  bootswatch = "flatly",
  base_font = font_google("Inter"),
  heading_font = font_google("Inter"),
  primary = "#2d6a4f",     # deep green
  secondary = "#6c757d",
  success = "#74c69d",
  info = "#8ecae6",
  warning = "#efb366",
  danger = "#c1121f",
  bg = "#f6f8f6",
  fg = "#2b2b2b"
)

ui <- fluidPage(
  theme = theme,
  tags$head(tags$style(HTML("
    .leaflet-container { min-height: 520px; border-radius:12px; }
    .card { border-radius: 16px; border: none; box-shadow:0 6px 18px rgba(0,0,0,.06); }
    .summary-card { padding:12px; border-radius:16px; box-shadow:0 2px 10px rgba(0,0,0,.06); background:#ffffff; }
    .app-title { font-weight: 800; letter-spacing:.2px; }
    .attribution { color:#6c757d; font-size: 0.9rem; margin-top: 6px; }
    .muted { color:#6c757d; }
    .btn { border-radius: 12px; }
    table.dataTable thead th { background:#e7f2ec; }
  "))),
  navbarPage(
    title = span(class="app-title", "Environmental & Anthropogenic Variables for US Campus Gardens"),
    id = "tabs",
    tabPanel(
      "Map & Summary",
      layout_sidebar(
        sidebar = sidebar(
          p("Click the map to place a marker and show the buffer. Nothing runs until you press ", strong("Fetch data"), "."),
          numericInput("lat", "Latitude", value = 44.943669, step = 0.0001),
          numericInput("lon", "Longitude", value = -93.187482, step = 0.0001),
          textInput("placename", "Place name (optional)", placeholder = "e.g., Campus Garden A"),
          sliderInput("bufm", "Buffer radius (meters)", min = 5, max = 5000, value = 25, step = 5),
          numericInput("tc_year", "TerraClimate year", value = 2021, min = 1958, max = 2024, step = 1),
          div(class = "muted", "Tip: changing buffer updates the drawing; data is fetched only on click of Fetch.")
        ),
        card(card_body(leafletOutput("map"))),
        card(
          card_header("Summary (wide format)"),
          card_body(
            div(class="summary-card", DTOutput("summary_tbl")),
            div(class="attribution",
                HTML("ACS via <em>tidycensus</em> • TerraClimate via <em>climateR</em> • Elevation via <em>elevatr</em> • NLCD 2021 via <em>FedData</em> • Roads via <em>tigris</em>")
            ),
            div(class="d-flex flex-wrap gap-2 mt-2",
                actionButton("go", "Fetch data", class = "btn btn-primary"),
                actionButton("clear", "Clear", class = "btn btn-outline-secondary"),
                downloadButton("download_csv", "Download CSV", class = "btn btn-success")
            )
          )
        )
      )
    ),
    tabPanel(
      "About",
      card(
        card_header("About this app"),
        card_body(
          h4("Purpose"),
          p("This tool provides quick, neighborhood-scale context for campus gardens and other urban ecology projects in the U.S. It summarizes anthropogenic and environmental variables around a user-selected point and buffer, so students and researchers can tie local biodiversity observations to place-based conditions."),
          
          h4("What it reports today"),
          tags$ul(
            tags$li("Elevation (m)"),
            tags$li("Nearest road distance (m)"),
            tags$li("Top NLCD 2021 land-cover class"),
            tags$li("Median household income (ACS 5-year) and housing unit density"),
            tags$li("TerraClimate mean monthly Tmax (°C) and precipitation (mm) for a chosen year")
          ),
          
          h4("Coming soon"),
          tags$ul(
            tags$li("Impervious surface (%) from NLCD impervious"),
            tags$li("Additional climate summaries and land-cover mixes"),
            tags$li("Export options and small-area reproducible reports")
          ),
          
          h4("How this supports TUBA"),
          p(
            "This app grew out of the Transboundary, Urban, Biodiversity, and Adaptation (TUBA) Research Coordination Network. ",
            "TUBA is an NSF-funded RCN that builds accessible undergraduate biology curriculum around urban agriculture, ",
            "with the goal of improving inclusion and retention by engaging students in authentic, place-based research.",
            tags$a(" Learn more at tuba-rcn.org", href = "https://www.tuba-rcn.org/", target = "_blank", rel = "noopener")
          ),
          p(
            "TUBA’s focus includes developing campus gardens as ecological laboratories and linking urban agriculture ",
            "to core competencies (e.g., systems thinking, interdisciplinary work) emphasized by AAAS’s ",
            tags$a("Vision and Change", href = "https://www.tuba-rcn.org/approach-policies", target = "_blank", rel = "noopener"),
            " recommendations."
          ),
          
          h4("Data sources"),
          tags$ul(
            tags$li(HTML("<strong>ACS (socioeconomics):</strong> tidycensus (Census Bureau ACS 5-year).")),
            tags$li(HTML("<strong>TerraClimate:</strong> climateR (monthly Tmax, precipitation).")),
            tags$li(HTML("<strong>Elevation (DEM):</strong> elevatr (AWS Terrain Tiles).")),
            tags$li(HTML("<strong>Land cover:</strong> NLCD 2021 via FedData.")),
            tags$li(HTML("<strong>Roads:</strong> TIGER/Line via tigris."))
          ),
          
          h4("Attribution & contact"),
          p("Developed by: Diego Ellis Soto, University of California, Berkeley."),
          p(tags$a(href = "mailto:diego.ellisoto@berkeley.edu", "diego.ellisoto@berkeley.edu")),
          tags$hr(),
          div(class = "muted",
              "TUBA is a National Science Foundation–funded Research Coordination Network focused on inclusive undergraduate biology education built around urban agriculture modules and community-connected campus gardens."
          )
        )
      )
    )
    
  )
)

# ---------- Server ----------
server <- function(input, output, session) {
  trigger <- reactiveVal(0)
  rv <- reactiveValues(click_lon = NULL, click_lat = NULL)
  values <- reactiveValues(wide = NULL)
  
  # map
  output$map <- renderLeaflet({
    leaflet(options = leafletOptions(doubleClickZoom = FALSE)) |>
      addProviderTiles(providers$CartoDB.Positron) |>
      setView(lng = input$lon, lat = input$lat, zoom = 16)
  })
  
  # draw marker/buffer/ring
  draw_selection <- function(lon, lat) {
    pt  <- st_sfc(st_point(c(lon, lat)), crs = 4326) |> st_sf()
    ptm <- st_transform(pt, 3857)
    buf <- st_buffer(ptm, dist = input$bufm) |> st_transform(4326) |> st_make_valid()
    
    mp <- leafletProxy("map") |>
      clearGroup("selection") |>
      addCircleMarkers(
        lng = lon, lat = lat,
        radius = 8, stroke = TRUE, weight = 3,
        color = "white", fillColor = "#2d6a4f", fillOpacity = 0.95,
        group = "selection"
      ) |>
      addPolygons(
        data = buf,
        fill = TRUE, fillOpacity = 0.18, weight = 2, color = "#2d6a4f",
        group = "selection",
        options = pathOptions(interactive = FALSE)
      ) |>
      addPolylines(
        data = buf, weight = 2, opacity = 0.9,
        dashArray = "5,5", color = "#6c757d", group = "selection",
        options = pathOptions(interactive = FALSE)
      ) |>
      flyTo(lng = lon, lat = lat, zoom = 18)
  }
  
  observeEvent(input$map_click, {
    lon <- input$map_click$lng; lat <- input$map_click$lat
    rv$click_lon <- lon; rv$click_lat <- lat
    updateNumericInput(session, "lat", value = lat)
    updateNumericInput(session, "lon", value = lon)
    draw_selection(lon, lat)
  })
  
  observeEvent(list(input$lat, input$lon), {
    if (is.finite(input$lon) && is.finite(input$lat)) {
      rv$click_lon <- input$lon; rv$click_lat <- input$lat
      draw_selection(input$lon, input$lat)
    }
  }, ignoreInit = TRUE)
  
  observeEvent(input$bufm, {
    if (!is.null(rv$click_lon) && !is.null(rv$click_lat)) draw_selection(rv$click_lon, rv$click_lat)
  })
  
  observeEvent(input$go, { trigger(isolate(trigger()) + 1) })
  
  observeEvent(input$clear, {
    leafletProxy("map") |> clearGroup("selection")
    rv$click_lon <- rv$click_lat <- NULL
    values$wide <- NULL
    output$summary_tbl <- DT::renderDT({
      DT::datatable(data.frame(), options = list(dom='t', paging=FALSE))
    })
  })
  
  # Build AOI from click or inputs
  get_current_buf <- reactive({
    if (!is.null(rv$click_lon) && !is.null(rv$click_lat)) {
      lon <- rv$click_lon; lat <- rv$click_lat
    } else { lon <- input$lon; lat <- input$lat }
    pt  <- st_sfc(st_point(c(lon, lat)), crs = 4326) |> st_sf()
    ptm <- st_transform(pt, 3857)
    buf <- st_buffer(ptm, dist = input$bufm) |> st_transform(4326) |> st_make_valid()
    list(pt = pt, buf = buf)
  })
  
  # ----- One-shot data fetch -----
  results <- eventReactive(trigger(), {
    withProgress(message = "Fetching data…", value = 0, {
      incProgress(0.08, detail = "Preparing location & buffer…")
      b <- get_current_buf()
      
      # Elevation
      radius <- input$bufm
      z <- if (radius < 75) 14 else if (radius < 300) 13 else 12
      incProgress(0.20, detail = "Getting elevation…")
      elev_mean <- NA_real_
      dem <- tryCatch(
        elevatr::get_elev_raster(locations = b$buf, z = z, src = "aws", clip = "locations"),
        error = function(e) NULL
      )
      if (!is.null(dem)) {
        dem <- terra::rast(dem)
        elev_mean <- exactextractr::exact_extract(dem, b$buf, "mean") |> as.numeric() |> round(2)
      }
      
      # TerraClimate
      yr <- as.integer(input$tc_year)
      start_d <- sprintf("%d-01-01", yr)
      end_d   <- sprintf("%d-12-31", yr)
      incProgress(0.40, detail = glue::glue("Downloading TerraClimate ({yr})…"))
      tmax_mean <- NA_real_
      p_mean    <- NA_real_
      tmax_stack <- get_tc_var(b$buf, "tmax", start_d, end_d)
      pr_stack   <- get_tc_var(b$buf, "pr",   start_d, end_d)
      if (inherits(tmax_stack, "SpatRaster") && terra::nlyr(tmax_stack) > 0) {
        tmax_mean_month <- terra::app(tmax_stack, mean, na.rm = TRUE)
        tmax_mean <- exactextractr::exact_extract(tmax_mean_month, b$buf, "mean") |> as.numeric() |> round(2)
      }
      if (inherits(pr_stack, "SpatRaster") && terra::nlyr(pr_stack) > 0) {
        pr_mean_month  <- terra::app(pr_stack,  mean, na.rm = TRUE)
        p_mean <- exactextractr::exact_extract(pr_mean_month,  b$buf, "mean") |> as.numeric() |> round(1)
      }
      
      # Admin lookup
      incProgress(0.58, detail = "Locating state/county/block group…")
      sc <- find_state_county(b$pt)
      bg <- NULL
      if (!is.null(sc)) bg <- find_block_group(b$pt, sc$state_fp, sc$county_fp)
      
      # ACS
      incProgress(0.70, detail = "Querying ACS…")
      med_inc <- NA_real_; hu_density <- NA_real_
      if (!is.null(sc)) {
        acs_tracts <- tidycensus::get_acs(
          geography = "tract",
          variables = c(med_income = "B19013_001", housing_units = "B25001_001"),
          year = 2023, geometry = TRUE, state = sc$state_fp, county = sc$county_fp,
          survey = "acs5", cache_table = TRUE
        ) |>
          select(GEOID, variable, estimate, geometry) |>
          st_as_sf() |>
          st_make_valid()
        
        acs_w <- acs_tracts |>
          st_set_geometry(NULL) |>
          tidyr::pivot_wider(names_from = variable, values_from = estimate) |>
          distinct(GEOID, .keep_all = TRUE)
        
        acs_sf <- acs_tracts |>
          st_cast("MULTIPOLYGON") |>
          group_by(GEOID) |>
          summarise(.groups = "drop") |>
          left_join(acs_w, by = "GEOID") |>
          st_as_sf()
        
        ov <- suppressWarnings(st_intersection(acs_sf |> st_transform(st_crs(b$buf)), b$buf))
        if (nrow(ov)) {
          ov$ov_area <- as.numeric(st_area(ov))
          med_inc <- ov |> arrange(desc(ov$ov_area)) |> slice(1) |> pull(med_income) |> as.numeric()
        }
        hu_units <- aw_sum(acs_sf, "housing_units", b$buf)
        buf_km2 <- as.numeric(st_area(st_transform(b$buf, 3857))) / 1e6
        hu_density <- ifelse(is.na(hu_units), NA_real_, hu_units / buf_km2)
      }
      
      # NLCD (2021) — weighted top class
      incProgress(0.82, detail = "Clipping NLCD 2021…")
      nlcd <- get_nlcd_2021_clip(b$buf)
      top_nlcd <- "-"
      if (inherits(nlcd, "SpatRaster")) {
        buf5070 <- sf::st_transform(b$buf, 5070)
        fr <- tryCatch(
          exactextractr::exact_extract(
            nlcd, buf5070,
            fun = function(df) {
              if (!nrow(df)) return(tibble(value = NA_integer_, weight = NA_real_))
              val_col <- setdiff(names(df), "coverage_fraction")
              if (!length(val_col)) return(tibble(value = NA_integer_, weight = NA_real_))
              df |>
                dplyr::filter(!is.na(.data[[val_col[1]]])) |>
                dplyr::group_by(v = .data[[val_col[1]]]) |>
                dplyr::summarise(weight = sum(coverage_fraction, na.rm = TRUE), .groups = "drop") |>
                dplyr::transmute(value = as.integer(v), weight)
            }
          ),
          error = function(e) NULL
        )
        if (!is.null(fr)) {
          nlcd_tab <- dplyr::bind_rows(fr) |>
            dplyr::group_by(value) |>
            dplyr::summarise(weight = sum(weight, na.rm = TRUE), .groups = "drop") |>
            dplyr::filter(!is.na(value), weight > 0) |>
            dplyr::mutate(share = weight / sum(weight)) |>
            dplyr::left_join(nlcd_class_table(), by = "value") |>
            dplyr::arrange(dplyr::desc(share))
          if (nrow(nlcd_tab)) {
            top_nlcd <- ifelse(!is.na(nlcd_tab$label[1]), nlcd_tab$label[1], as.character(nlcd_tab$value[1]))
          }
        }
      }
      
      # Nearest road
      incProgress(0.92, detail = "Measuring distance to nearest road…")
      road_dist_m <- NA_real_
      if (!is.null(sc)) {
        roads_cty <- tryCatch(
          tigris::roads(state = sc$state_fp, county = sc$county_fp, year = 2023),
          error = function(e) NULL
        )
        if (!is.null(roads_cty) && nrow(roads_cty)) {
          clip_poly <- if (!is.null(bg)) bg else st_as_sf(b$buf)
          clip_poly_r <- st_transform(clip_poly, st_crs(roads_cty))
          roads_clipped <- suppressWarnings(st_intersection(st_as_sf(roads_cty), st_make_valid(clip_poly_r)))
          if (nrow(roads_clipped) == 0)
            roads_clipped <- suppressWarnings(st_crop(st_as_sf(roads_cty), st_bbox(clip_poly_r)))
          if (nrow(roads_clipped)) {
            pt_m <- st_transform(b$pt, 3857)
            roads_m <- st_transform(roads_clipped, 3857)
            dists <- st_distance(pt_m, roads_m)
            road_dist_m <- as.numeric(min(dists, na.rm = TRUE))
          }
        }
      }
      
      incProgress(1.00, detail = "Done")
      
      list(
        year = yr,
        elev_mean = elev_mean,
        p_mean = p_mean,
        tmax_mean = tmax_mean,
        med_inc = med_inc,
        hu_density = hu_density,
        top_nlcd = top_nlcd,
        road_dist_m = road_dist_m
      )
    })
  }, ignoreInit = TRUE)
  
  # ---------- Wide summary (1 row) with NSE-safe year ----------
  output$summary_tbl <- renderDT({
    res <- results()
    if (is.null(res)) {
      if (!is.null(values$wide)) {
        return(DT::datatable(values$wide, options = list(dom='t', paging=FALSE, scrollX=TRUE)))
      } else {
        return(DT::datatable(data.frame(), options = list(dom='t', paging=FALSE)))
      }
    }
    
    lat <- if (!is.null(rv$click_lat)) rv$click_lat else input$lat
    lon <- if (!is.null(rv$click_lon)) rv$click_lon else input$lon
    nm  <- ifelse(nzchar(input$placename), input$placename, "")
    yr  <- res$year
    
    # build column names once
    tmax_col_pretty <- glue::glue("Mean monthly Tmax (°C), {yr}")
    prcp_col_pretty <- glue::glue("Mean monthly precip (mm), {yr}")
    tmax_col_csv    <- glue::glue("Mean monthly Tmax (degC), {yr}")
    
    # UI table (pretty symbols)
    df_wide <- tibble::tibble(
      Name = nm,
      Latitude = round(lat, 6),
      Longitude = round(lon, 6),
      `Buffer radius (m)` = input$bufm,
      `Elevation mean (m)` = res$elev_mean,
      `Median HH income (USD)` = ifelse(is.na(res$med_inc), NA, res$med_inc),
      `Housing units density (units/km²)` = ifelse(is.na(res$hu_density), NA, round(res$hu_density, 1)),
      `Top NLCD class (2021)` = res$top_nlcd,
      `Nearest road distance (m)` = ifelse(is.na(res$road_dist_m), NA, round(res$road_dist_m, 2))
    ) |>
      dplyr::mutate(
        !!tmax_col_pretty := res$tmax_mean,
        !!prcp_col_pretty := res$p_mean
      )
    
    # CSV-safe copy (ASCII headers)
    values$wide <- df_wide |>
      dplyr::rename(`Housing units density (units/km2)` = `Housing units density (units/km²)`) |>
      dplyr::mutate(!!tmax_col_csv := .data[[tmax_col_pretty]]) |>
      dplyr::select(-all_of(tmax_col_pretty))
    
    datatable(
      df_wide, rownames = FALSE,
      options = list(dom = 't', paging = FALSE, scrollX = TRUE),
      class = "compact stripe hover"
    )
  })
  
  # ---------- Download CSV (wide, with BOM for Excel) ----------
  output$download_csv <- downloadHandler(
    filename = function() {
      ts <- format(Sys.time(), "%Y%m%d_%H%M%S")
      paste0("summary_", ts, ".csv")
    },
    content = function(file) {
      df <- if (!is.null(values$wide)) values$wide else tibble::tibble()
      readr::write_excel_csv(df, file, na = "NA")  # UTF-8 + BOM
    }
  )
}

shinyApp(ui, server)
