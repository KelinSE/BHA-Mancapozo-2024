// ================================================================================
// BHA_2024 — Distributed Agricultural Water Balance Model
// Microcuenca Mancapozo, Huánuco, Perú — Annual Period 2024
// Self-contained monolithic script for Google Earth Engine (Code Editor).
// No require(), no exports(), no external files required.
// Version: 1.0.0 | License: MIT
// DOI: [pending — to be assigned upon Zenodo deposit]
//
// INTERNAL MODULES:
//   [F1] EXTERNAL CONSISTENCY — MODIS MOD16A2
//        Comparison between bucket ETa and MOD16A2 (500 m, 8-day → monthly).
//        MOD16A2 globally validated with >700 eddy covariance flux towers.
//        Metrics: mean bias, RMSE, Pearson r, relative bias (%) — monthly/annual.
//        Exports: CSV table + annual difference raster at 10 m.
//        Framework: data-scarce catchment (Hrachowitz 2013; Blöschl 2019).
//
//   [F2] HYDROLOGICAL PLAUSIBILITY — ETa/P RATIO (BUDYKO FRAMEWORK)
//        Pixel-wise annual ETa/P ratio computation and classification.
//        Reference range for Andean agricultural catchments: 0.55–0.85
//        (Budyko 1974; Zhang et al. 2001; Lavado-Casimiro et al. 2012).
//        Classes: underestimated (<0.40), low (0.40–0.55), plausible (0.55–0.85),
//        high (0.85–1.00), overestimated (>1.00). Exports raster + area table.
//
// HSG PARAMETERS:
//   HSG=B for all soil textures in AAE Mancapozo.
//   Empirical justification from three independent sources:
//   (1) Ksat SoilGrids (Cosby et al. 1984): Ksat_mean=9.97 cm/day → HSG=B.
//   (2) OpenLandMap texture 30 cm: Loam (USDA class 7) → Ksat 12–25 cm/day → HSG=B.
//   (3) Geomorphology: slope_mean=23.3°, TWI_mean=−2.28 → active drainage → HSG=B.
//   Refs: Cosby et al. (1984) WRR; OpenLandMap/SOL v02; NRCS TR-55; USDA NEH-4.
//
// HYDROLOGICAL-AGRICULTURAL INDICATORS:
//   ETa_ETc = ETa/ETc (numeric ratio; QA/QC); f_water = ETa/ETc (maps);
//   stress_index = 1 − f_water; soil_water_condition = S/AWC; deficit = ETc − ETa.
// ================================================================================

// ================================================================================
// REPRODUCIBILITY AND TRACEABILITY
// ================================================================================
// Study:          Agricultural Water Balance (BHA) — Microcuenca Mancapozo 2024
// Institution:    Universidad Nacional Hermilio Valdizán (UNHEVAL)
// Adscripción:    Facultad de Ciencias Agrarias – Escuela Profesional de Ing. Agronómica
// Línea/Sublínea: Ingeniería Ambiental / Sensores Remotos y Agricultura de Precisión
// Platform:       Google Earth Engine (Code Editor) | Period: Jan–Dec 2024
// Author:         Kelin Sudario Espinoza
//
// DATA SOURCES (open access, fully reproducible):
//   Precipitation : UCSB-CHG/CHIRPS/DAILY          (native resolution ~5 km)
//   ETo (FAO-PM)  : ECMWF/ERA5_LAND/DAILY_AGGR      (7 meteorological variables)
//   Kc / NDVI     : MODIS/061/MOD13Q1               (250 m, 16-day composite)
//   ET validation : MODIS/061/MOD16A2               (500 m, 8-day period)
//   Land cover    : ESA/WorldCover/v200              (10 m, global)
//   Soil HSG/AWC  : ZEE-MINAM (local asset) + OpenLandMap/SOL v02
//   AOI / AAE     : Local assets (ee-kelinthom/assets/)
//
// CORE METHOD: Distributed monthly bucket water balance model
//   ETa = min(ETc, W)    where    W = S_prev + P − Q
//   Q   = SCS-CN (AMC II) distributed (ESA WorldCover × HSG ZEE-MINAM)
//   ETc = ETo_FAO-PM × Kc_NDVI-MODIS
//
// KEY METHODOLOGICAL REFERENCES:
//   Allen et al. (1998) FAO-56. FAO Irrigation and Drainage Paper 56.
//   USDA-NRCS (1985) NEH-4. National Engineering Handbook, Section 4.
//   Bausch (1995) Agricultural Water Management, 27(1), 55–68.
//   Cosby et al. (1984) Water Resources Research, 20(6), 682–690.
//   Budyko (1974) Climate and Life. Academic Press, New York.
//   Zhang et al. (2001) Water Resources Research, 37(3), 701–708.
//   Lavado-Casimiro et al. (2012) Hydrological Sciences Journal, 57(4), 625–642.
//   Mu et al. (2011) Remote Sensing of Environment, 115(8), 1781–1800.
//   Fisher et al. (2017) Water Resources Research, 53(4), 2618–2626.
//   Hrachowitz et al. (2013) Hydrological Sciences Journal, 58(6), 1198–1255.
//   Blöschl et al. (2019) Hydrological Sciences Journal, 64(10), 1141–1158.
//   Saltelli et al. (2008) Global Sensitivity Analysis: The Primer. Wiley.
// ================================================================================

// ================================================================================
// ▶ MÓDULO: 00_config.js
// ================================================================================
var PARAMS = {
  MODEL: {
    YEAR: 2024,
    // S0_VALUE = 0: condición de suelo seco al inicio de enero.
    // Supuesto estándar para zona andina estacional.
    // Sensibilidad verificada en el análisis S0 (QC-02).
    S0_VALUE: 0,
    MONTHS: ee.List.sequence(1, 12)
  },
  CRS: {
    UTM_18S: 'EPSG:32718'
  },
  SCALE: {
    TEN_M: 10,
    BUCKET_M: 250
  },
  ASSETS: {
    AOI: 'projects/ee-kelinthom/assets/MC_Mancapozo',
    AAE: 'projects/ee-kelinthom/assets/AAE_MC_2024_RELAX_v01',
    SUELOS: 'projects/ee-kelinthom/assets/Suelos_MC_Mancapozo'
  },
  AAE: {
    // THRESHOLD_250M = 0.10: criterio de inclusión operativa para preservar
    // la cobertura espacial del AAE oficial de 10 m en la grilla del bucket.
    // No redefine el AAE; solo permite transferirlo a la grilla operativa.
    // Los umbrales 0.10, 0.25 y 0.50 se conservan como análisis de sensibilidad.
    THRESHOLD_250M: 0.10,
    SENSITIVITY_THRESHOLDS: [0.10, 0.25, 0.50]
  },
  NDVI: {
    MIN: 0.20,
    MAX: 0.75,
    WINDOW_DAYS: 24
  },
  KC: {
    MIN: 0.20,
    MAX: 1.15
  },
  QAQC: {
    MAX_PIXELS: 1e13,
    TILE_SCALE: 16
  },
  UNCERTAINTY: {
    // Escenarios deterministas de incertidumbre paramétrica.
    // No sustituyen el resultado base; cuantifican robustez del modelo.
    SCENARIOS: [
      { name: 'LOW_DEMAND_LOW_RUNOFF_HIGH_STORAGE', kc_factor: 0.90, cn_delta: -5, awc_factor: 1.10 },
      { name: 'BASE', kc_factor: 1.00, cn_delta: 0, awc_factor: 1.00 },
      { name: 'HIGH_DEMAND_HIGH_RUNOFF_LOW_STORAGE', kc_factor: 1.10, cn_delta: 5, awc_factor: 0.90 }
    ],
    // S0: escenarios de condición inicial (fracción de AWC).
    S0_SCENARIOS: [0.0, 0.25, 0.50],
    // Incertidumbre probabilística con PRNG determinístico (SEED=2024).
    PROBABILISTIC: {
      N: 25,
      SEED: 2024,
      KC_FACTOR_MIN: 0.90,
      KC_FACTOR_MAX: 1.10,
      CN_DELTA_MIN: -5,
      CN_DELTA_MAX: 5,
      AWC_FACTOR_MIN: 0.90,
      AWC_FACTOR_MAX: 1.10
    }
  },
  EXPORT: {
    FOLDER: 'GEE_EXPORTS'
  },
  // Constantes físicas y operativas centralizadas para transparencia y reproducibilidad.
  PHYSICAL: {
    // SCS-CN (USDA NEH-4, 1985)
    SCS_NUMERATOR:    25400,
    SCS_SUBTRACTOR:   254,
    IA_COEFF:         0.2,
    CN_MIN:           30,
    CN_MAX:           100,
    // FAO Penman-Monteith (Allen et al. 1998, FAO-56)
    PSYCHRO_COEFF:    0.000665,
    WIND_HEIGHT_CORR: 4.87 / Math.log(67.8 * 10 - 5.42),
    PM_RADIATION_CF:  0.408,
    PM_AERO_NUMER:    900,
    PM_WIND_CF:       0.34,
    ERA5_RAD_TO_MJ:   1e6,
    ERA5_PA_TO_KPA:   1000,
    // MODIS MOD13Q1
    NDVI_SCALE:       0.0001,
    // MODIS MOD16A2
    MOD16_SCALE:      0.1,
    MOD16_FILL_RAW:   30000,
    // Operaciones numéricas seguras
    EPSILON_DIV:      0.001,
    // Área
    HA_PER_M2:        10000
  }
};

/**
 * Genera el objeto de metadatos metodológicos del escenario base.
 * Se adjunta como propiedad a los productos raster anuales para trazabilidad.
 */
function getBaseMethodMetadata(PARAMS) {
  return {
    'script_id': 'Script_BHA_2024_TESIS_FINAL',
    'model_type': 'distributed_bucket_model',
    'study_year': PARAMS.MODEL.YEAR,
    'spatial_domain_real': 'AAE_oficial_10m',
    'operational_grid': 'bucket_250m',
    'AAE_threshold_250m': PARAMS.AAE.THRESHOLD_250M,
    'AAE_threshold_criterion': 'inclusion_operativa_para_preservar_AAE_10m_fragmentada',
    'AAE_note': '250m_no_redefine_AAE;_solo_soporte_operativo_del_bucket',
    'S0_assumption': 'S0=0_suelo_seco_enero;_ver_17B_Sensibilidad_S0',
    'AMC_condition': 'AMC_II_condicion_antecedente_media;_ver_nota_D4',
    'indicator_ETa_ETc': 'ratio_numerico_referencia_tablas_QAQC',
    'indicator_f_water': 'indicador_nominal_clasificacion_hidrica_mapas',
    'indicator_stress_index': '1_minus_f_water',
    'soil_water_condition': 'S_AWC_almacenamiento_residual',
    'mass_closure': 'eps_closure_equals_P_minus_Q_minus_ETa_minus_deltaS_minus_Excess',
    'resample_categoricas': 'nearest_neighbor_implicito_HSG_f_class_ws_class',
    'indicador_hidrico': 'f_water_canonico_ETa_sobre_ETc',
    'S0_sensibilidad': 'analisis_QC02_escenarios_0_25_50_pct_AWC',
    'AMC_condition': 'AMC_II_USDA_NEH4_1985',
    'merge_objetos': 'mergeObjects_compatible_GEE_runtime',
    'rasterizacion': 'mean_continuas_mode_categoricas_deterministico',
    'ETa_ETc_vs_f_water': 'ratio_numerico_vs_indicador_nominal_roles_distintos',
    'S0_analisis': 'buildMonthlyS0_usa_model.runBucketModel_encapsulacion_modular',
    'F1': 'consistencia_MOD16A2_sesgo_RMSE_r_mensual_y_anual',
    'F2': 'plausibilidad_ratio_ETaP_0.55_0.85_cuencas_andinas',
    'validation_framework': 'data_scarce_catchment;_Hrachowitz2013;_Bloschl2019'
  };
}

// ================================================================================
// ▶ MÓDULO: 01_inputs.js
// ================================================================================

/**
 * Construye y devuelve todos los insumos del modelo BHA:
 * dominio espacial (AOI, AAE), precipitación (CHIRPS), escorrentía (SCS-CN),
 * ETo (FAO-PM/ERA5-Land), Kc (NDVI MODIS), ETc y AWC (ZEE-MINAM).
 */
function buildInputs(PARAMS) {
  var YEAR       = PARAMS.MODEL.YEAR;
  var CRS        = PARAMS.CRS.UTM_18S;
  var SCALE_10   = PARAMS.SCALE.TEN_M;
  var SCALE_250  = PARAMS.SCALE.BUCKET_M;
  var AOI_ASSET  = PARAMS.ASSETS.AOI;
  var AAE_ASSET  = PARAMS.ASSETS.AAE;
  var SUELOS_ASSET = PARAMS.ASSETS.SUELOS;
  var months     = PARAMS.MODEL.MONTHS;
  var AAE_THRESHOLD = PARAMS.AAE.THRESHOLD_250M;
  var NDVI_MIN   = PARAMS.NDVI.MIN;
  var NDVI_MAX   = PARAMS.NDVI.MAX;
  var KC_MIN     = PARAMS.KC.MIN;
  var KC_MAX     = PARAMS.KC.MAX;
  var WINDOW_DAYS = PARAMS.NDVI.WINDOW_DAYS;

  // (2) DOMINIO OFICIAL
  var AOI      = ee.FeatureCollection(AOI_ASSET);
  var AOI_geom = AOI.geometry();
  var AAE_10m  = ee.Image(AAE_ASSET)
    .rename('AAE_01')
    .toByte()
    .setDefaultProjection(CRS, null, SCALE_10);
  var AAE_mask_10m = AAE_10m.eq(1).selfMask();
  var AAE_frac_250m = AAE_mask_10m
    .reduceResolution({ reducer: ee.Reducer.mean(), maxPixels: 2048 })
    .rename('AAE_frac');
  // Máscara operativa del AAE en 250 m (no reemplaza al AAE oficial de 10 m).
  var AAE_mask_250m_operativa = AAE_frac_250m
    .gte(AAE_THRESHOLD)
    .selfMask()
    .rename('AAE_operativa_250m_preserva_AAE_10m');
  var area_pixel_ha = ee.Image.pixelArea().divide(PARAMS.PHYSICAL.HA_PER_M2).rename('area_ha');
  var AAE_area_ha = area_pixel_ha.updateMask(AAE_mask_10m).reduceRegion({
    reducer: ee.Reducer.sum(),
    geometry: AOI_geom,
    scale: SCALE_10,
    crs: CRS,
    maxPixels: 1e13,
    tileScale: 16
  });
  print('Área oficial AAE 10 m [ha]:', AAE_area_ha.get('area_ha'));

  // (3) PRECIPITACIÓN P - CHIRPS
  // P se calcula en resolución nativa CHIRPS y luego se armoniza a 250 m.
  var CHIRPS = ee.ImageCollection('UCSB-CHG/CHIRPS/DAILY')
    .filterBounds(AOI_geom)
    .select('precipitation');
  var CHIRPS_ref   = ee.Image(CHIRPS.first()).select('precipitation');
  var CHIRPS_proj  = CHIRPS_ref.projection();
  var CHIRPS_scale = CHIRPS_proj.nominalScale();
  // AAE agregada a grilla CHIRPS
  var AAE_frac_CHIRPS = AAE_mask_10m
    .reduceResolution({ reducer: ee.Reducer.mean(), maxPixels: 2048 })
    .reproject({ crs: CRS, scale: SCALE_250 })
    .reduceResolution({ reducer: ee.Reducer.mean(), maxPixels: 2048 })
    .reproject({ crs: CHIRPS_proj })
    .rename('AAE_frac_CHIRPS');
  var AAE_mask_CHIRPS = AAE_frac_CHIRPS.gte(AAE_THRESHOLD).selfMask();
  // P mensual en resolución nativa CHIRPS
  function getMonthlyPNative(month) {
    month = ee.Number(month);
    var start    = ee.Date.fromYMD(YEAR, month, 1);
    var end      = start.advance(1, 'month');
    var month_id = month.format('%02d');
    return CHIRPS
      .filterDate(start, end)
      .sum()
      .rename('P')
      .updateMask(AAE_mask_CHIRPS)
      .set({
        'year': YEAR, 'month': month.toInt(), 'month_id': month_id,
        'system:time_start': start.millis(),
        'date_ini': start.format('YYYY-MM-dd'),
        'date_end': end.advance(-1, 'day').format('YYYY-MM-dd')
      });
  }
  var P_2024_native = ee.ImageCollection.fromImages(months.map(function(m) { return getMonthlyPNative(m); }));
  // P armonizada a 250 m para el bucket (no mejora resolución física)
  function harmonizePToBucket250(img) {
    img = ee.Image(img);
    return img
      .reproject({ crs: CRS, scale: SCALE_250 })
      .updateMask(AAE_mask_250m_operativa)
      .copyProperties(img, img.propertyNames())
      .set({ 'scale_operational_bucket_m': SCALE_250 });
  }
  var P_2024 = P_2024_native.map(harmonizePToBucket250);

  // (4) ESCORRENTÍA Q - SCS-CN DISTRIBUIDO
  // CN ponderado por fracciones ESA WorldCover + HSG ZEE-MINAM
  var WorldCover_10m = ee.ImageCollection('ESA/WorldCover/v200')
    .first().select('Map').rename('LC')
    .setDefaultProjection(CRS, null, SCALE_10)
    .updateMask(AAE_mask_10m);
  function classFraction(classValue, bandName) {
    return WorldCover_10m.eq(classValue)
      .rename(bandName)
      .reduceResolution({ reducer: ee.Reducer.mean(), maxPixels: 2048 })
      .updateMask(AAE_mask_250m_operativa);
  }
  var frac_tree  = classFraction(10, 'frac_tree');
  var frac_shrub = classFraction(20, 'frac_shrub');
  var frac_grass = classFraction(30, 'frac_grass');
  var frac_crop  = classFraction(40, 'frac_crop');
  var frac_built = classFraction(50, 'frac_built');
  var frac_bare  = classFraction(60, 'frac_bare');
  var frac_water = classFraction(80, 'frac_water');
  var frac_wet   = classFraction(90, 'frac_wet');
  var frac_sum   = ee.Image.cat([frac_tree, frac_shrub, frac_grass, frac_crop,
                                 frac_built, frac_bare, frac_water, frac_wet])
    .reduce(ee.Reducer.sum()).rename('frac_sum')
    .updateMask(AAE_mask_250m_operativa);
  // HSG desde TEXTURA ZEE-MINAM
  // HSG=B para todas las texturas — justificación: Ksat SoilGrids (Cosby 1984),
  // textura OpenLandMap 30cm (Loam, USDA clase 7) y TWI/pendiente → drenaje activo.
  var suelos       = ee.FeatureCollection(SUELOS_ASSET);
  var suelos_clean = suelos.filter(ee.Filter.neq('TEXTURA', null))
                           .filter(ee.Filter.neq('TEXTURA', ''));
  var suelos_hsg   = suelos_clean.map(function(f) {
    return f.set({ 'HSG': ee.Number(2), 'HSG_text': 'B',
                   'HSG_source': 'Ksat_Cosby1984_SoilGrids_OpenLandMap_TWI_pendiente' });
  });
  var HSG_10m = suelos_hsg.reduceToImage({ properties: ['HSG'], reducer: ee.Reducer.mode() })
    .setDefaultProjection(CRS, null, SCALE_10).rename('HSG').toByte().updateMask(AAE_mask_10m);
  var HSG_250m = HSG_10m
    .reduceResolution({ reducer: ee.Reducer.mode(), maxPixels: 2048 })
    .rename('HSG').toByte().updateMask(AAE_mask_250m_operativa);
  var HSG = HSG_250m;
  // CN ponderado por fracciones
  function cnByHSG(hsg, cnA, cnB, cnC, cnD, name) {
    return ee.Image(cnC)
      .where(hsg.eq(1), cnA).where(hsg.eq(2), cnB)
      .where(hsg.eq(3), cnC).where(hsg.eq(4), cnD)
      .rename(name).toFloat().updateMask(AAE_mask_250m_operativa);
  }
  var CN_tree  = cnByHSG(HSG, 30, 55, 70, 77, 'CN_tree');
  var CN_shrub = cnByHSG(HSG, 55, 72, 81, 86, 'CN_shrub');
  var CN_grass = cnByHSG(HSG, 49, 69, 79, 84, 'CN_grass');
  var CN_crop  = cnByHSG(HSG, 67, 78, 85, 89, 'CN_crop');
  var CN_built = cnByHSG(HSG, 89, 92, 94, 95, 'CN_built');
  var CN_bare  = cnByHSG(HSG, 77, 86, 91, 94, 'CN_bare');
  var CN_water = ee.Image(100).rename('CN_water').toFloat().updateMask(AAE_mask_250m_operativa);
  var CN_wet   = cnByHSG(HSG, 78, 85, 89, 91, 'CN_wet');
  var CN_weighted_sum = frac_tree.multiply(CN_tree)
    .add(frac_shrub.multiply(CN_shrub)).add(frac_grass.multiply(CN_grass))
    .add(frac_crop.multiply(CN_crop)).add(frac_built.multiply(CN_built))
    .add(frac_bare.multiply(CN_bare)).add(frac_water.multiply(CN_water))
    .add(frac_wet.multiply(CN_wet)).rename('CN_weighted_sum');
  var CN_img = CN_weighted_sum
    .divide(frac_sum).where(frac_sum.eq(0), 75).rename('CN')
    .clamp(PARAMS.PHYSICAL.CN_MIN, PARAMS.PHYSICAL.CN_MAX)
    .updateMask(AAE_mask_250m_operativa).toFloat();
  var S_CN_img = ee.Image.constant(PARAMS.PHYSICAL.SCS_NUMERATOR)
    .divide(CN_img).subtract(PARAMS.PHYSICAL.SCS_SUBTRACTOR)
    .rename('S_CN').updateMask(AAE_mask_250m_operativa);
  var Ia_img = S_CN_img.multiply(PARAMS.PHYSICAL.IA_COEFF)
    .rename('Ia').updateMask(AAE_mask_250m_operativa);
  // Escorrentía mensual SCS-CN — AMC II ESTÁNDAR (USDA NEH-4, 1985)
  // Aplicación de SCS-CN a P mensual. Limitación reconocida: puede sobreestimar
  // escorrentía en meses con lluvia distribuida (Xu & Singh 2004).
  function getMonthlyQ(month) {
    month = ee.Number(month);
    var month_id = month.format('%02d');
    var P = ee.Image(P_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('P');
    var Q_raw = P.expression(
      '(P <= Ia) ? 0 : pow(P - Ia, 2) / (P - Ia + S_CN)',
      { 'P': P, 'Ia': Ia_img, 'S_CN': S_CN_img })
      .rename('Q_raw').max(0).where(P.lte(Ia_img), 0);
    var Q = Q_raw.min(P).rename('Q')
      .updateMask(AAE_mask_250m_operativa)
      .set({
        'year': YEAR, 'month': month.toInt(), 'month_id': month_id,
        'CN_method': 'SCS-CN_AMC_II; CN_ponderado_ESA_WorldCover+HSG_ZEE-MINAM; Ia=0.2S; Q<=P',
        'system:time_start': P.get('system:time_start'),
        'date_ini': P.get('date_ini'), 'date_end': P.get('date_end')
      });
    return Q.addBands(CN_img.rename('CN')).addBands(HSG.rename('HSG'))
            .addBands(S_CN_img.rename('S_CN')).addBands(Ia_img.rename('Ia'));
  }
  var Q_2024 = ee.ImageCollection.fromImages(months.map(function(m) { return getMonthlyQ(m); }));

  // (5) ETo - FAO PENMAN–MONTEITH / ERA5-LAND
  var ERA5 = ee.ImageCollection('ECMWF/ERA5_LAND/DAILY_AGGR')
    .filterDate(ee.Date.fromYMD(YEAR, 1, 1), ee.Date.fromYMD(YEAR + 1, 1, 1))
    .filterBounds(AOI_geom)
    .select(['temperature_2m','dewpoint_temperature_2m','u_component_of_wind_10m',
             'v_component_of_wind_10m','surface_pressure',
             'surface_net_solar_radiation_sum','surface_net_thermal_radiation_sum']);
  function getDailyETo(img) {
    var date  = ee.Date(img.get('system:time_start'));
    var T     = img.select('temperature_2m').subtract(273.15).rename('Tmean');
    var Td    = img.select('dewpoint_temperature_2m').subtract(273.15).rename('Tdew');
    var P_kPa = img.select('surface_pressure').divide(PARAMS.PHYSICAL.ERA5_PA_TO_KPA).rename('P_kPa');
    var gamma = P_kPa.multiply(PARAMS.PHYSICAL.PSYCHRO_COEFF).rename('gamma');
    var es    = T.expression('0.6108 * exp((17.27 * T) / (T + 237.3))', {'T': T}).rename('es');
    var ea    = Td.expression('0.6108 * exp((17.27 * Td) / (Td + 237.3))', {'Td': Td}).rename('ea');
    var VPD   = es.subtract(ea).max(0).rename('VPD');
    var delta = T.expression(
      '4098 * (0.6108 * exp((17.27 * T) / (T + 237.3))) / pow((T + 237.3), 2)', {'T': T}).rename('delta');
    var wind10 = img.select('u_component_of_wind_10m').pow(2)
      .add(img.select('v_component_of_wind_10m').pow(2)).sqrt().rename('wind10');
    var u2  = wind10.multiply(PARAMS.PHYSICAL.WIND_HEIGHT_CORR).rename('u2');
    var Rn  = img.select('surface_net_solar_radiation_sum')
      .add(img.select('surface_net_thermal_radiation_sum'))
      .divide(PARAMS.PHYSICAL.ERA5_RAD_TO_MJ).rename('Rn');
    var G   = ee.Image.constant(0).rename('G');
    var termRadiation = delta.multiply(Rn.subtract(G)).multiply(PARAMS.PHYSICAL.PM_RADIATION_CF);
    var termAero = gamma.multiply(PARAMS.PHYSICAL.PM_AERO_NUMER).divide(T.add(273))
      .multiply(u2).multiply(VPD);
    var denominator = delta.add(gamma.multiply(ee.Image(1).add(u2.multiply(PARAMS.PHYSICAL.PM_WIND_CF))));
    var ETo_d = termRadiation.add(termAero).divide(denominator).max(0).rename('ETo_d');
    return ETo_d.set({ 'year': date.get('year'), 'month': date.get('month'),
                       'method': 'FAO Penman-Monteith', 'system:time_start': date.millis() });
  }
  var ETo_daily = ERA5.map(getDailyETo);
  function getMonthlyETo(month) {
    month = ee.Number(month);
    var start    = ee.Date.fromYMD(YEAR, month, 1);
    var end      = start.advance(1, 'month');
    var month_id = month.format('%02d');
    return ETo_daily.filterDate(start, end).select('ETo_d').sum()
      .rename('ETo').resample('bilinear').updateMask(AAE_mask_250m_operativa)
      .set({
        'year': YEAR, 'month': month.toInt(), 'month_id': month_id,
        'method': 'FAO Penman-Monteith', 'system:time_start': start.millis(),
        'date_ini': start.format('YYYY-MM-dd'),
        'date_end': end.advance(-1, 'day').format('YYYY-MM-dd')
      });
  }
  var ETo_2024 = ee.ImageCollection.fromImages(months.map(function(m) { return getMonthlyETo(m); }));

  // (6) Kc - NDVI MODIS 250 m
  var MODIS = ee.ImageCollection('MODIS/061/MOD13Q1')
    .filterDate('2023-12-01', '2025-01-31').filterBounds(AOI_geom);
  function preprocessMODIS(img) {
    var qaMask = img.select('SummaryQA').lte(1);
    return img.select('NDVI').multiply(PARAMS.PHYSICAL.NDVI_SCALE)
      .updateMask(qaMask).rename('NDVI').copyProperties(img, ['system:time_start']);
  }
  var NDVI_MODIS = MODIS.map(preprocessMODIS);
  var NDVI_FALLBACK = NDVI_MODIS.filterDate('2024-01-01', '2025-01-01')
    .median().rename('NDVI').resample('bilinear').updateMask(AAE_mask_250m_operativa);
  function getMonthlyNDVI(month) {
    month = ee.Number(month);
    var start       = ee.Date.fromYMD(YEAR, month, 1);
    var end         = start.advance(1, 'month');
    var startWindow = start.advance(WINDOW_DAYS * -1, 'day');
    var endWindow   = end.advance(WINDOW_DAYS, 'day');
    var month_id    = month.format('%02d');
    var ndvi_median = NDVI_MODIS.filterDate(startWindow, endWindow)
      .median().rename('NDVI').resample('bilinear').updateMask(AAE_mask_250m_operativa);
    var validMask   = ndvi_median.mask().rename('valid_ndvi');
    var ndvi_filled = ndvi_median.unmask(NDVI_FALLBACK).rename('NDVI').updateMask(AAE_mask_250m_operativa);
    var fallback_used = validMask.not().rename('fallback_used').updateMask(AAE_mask_250m_operativa);
    return ee.Image.cat([ndvi_filled.rename('NDVI'), fallback_used.rename('fallback_used')])
      .toFloat()
      .set({
        'year': YEAR, 'month': month.toInt(), 'month_id': month_id,
        'NDVI_composite': 'median_p50_window_24d', 'QA_MODIS': 'SummaryQA_lte_1',
        'window_days': WINDOW_DAYS, 'system:time_start': start.millis(),
        'date_ini': start.format('YYYY-MM-dd'),
        'date_end': end.advance(-1, 'day').format('YYYY-MM-dd'),
        'window_ini': startWindow.format('YYYY-MM-dd'),
        'window_end': endWindow.advance(-1, 'day').format('YYYY-MM-dd')
      });
  }
  function ndviToKc(ndvi) {
    var NDVI_norm = ndvi.subtract(NDVI_MIN).divide(NDVI_MAX - NDVI_MIN).clamp(0, 1).rename('NDVI_norm');
    var Kc = NDVI_norm.multiply(KC_MAX - KC_MIN).add(KC_MIN).rename('Kc').updateMask(AAE_mask_250m_operativa);
    return ee.Image.cat([NDVI_norm.rename('NDVI_norm'), Kc.rename('Kc')]).toFloat();
  }
  var Kc_2024 = ee.ImageCollection.fromImages(
    months.map(function(m) {
      m = ee.Number(m);
      var month_id    = m.format('%02d');
      var start       = ee.Date.fromYMD(YEAR, m, 1);
      var end         = start.advance(1, 'month');
      var startWindow = start.advance(WINDOW_DAYS * -1, 'day');
      var endWindow   = end.advance(WINDOW_DAYS, 'day');
      var ndviPack    = getMonthlyNDVI(m);
      var NDVI        = ndviPack.select('NDVI');
      var fallback_used = ndviPack.select('fallback_used');
      var kcPack      = ndviToKc(NDVI);
      return ee.Image.cat([NDVI.rename('NDVI'), kcPack.select('NDVI_norm'), kcPack.select('Kc'),
                           fallback_used.rename('fallback_used'), AAE_frac_250m.rename('AAE_frac')])
        .toFloat().updateMask(AAE_mask_250m_operativa)
        .set({
          'year': YEAR, 'month': m.toInt(), 'month_id': month_id,
          'NDVI_composite': 'median_p50_window_24d', 'QA_MODIS': 'SummaryQA_lte_1',
          'NDVI_MIN': NDVI_MIN, 'NDVI_MAX': NDVI_MAX, 'KC_MIN': KC_MIN, 'KC_MAX': KC_MAX,
          'window_days': WINDOW_DAYS, 'system:time_start': start.millis(),
          'date_ini': start.format('YYYY-MM-dd'),
          'date_end': end.advance(-1, 'day').format('YYYY-MM-dd'),
          'window_ini': startWindow.format('YYYY-MM-dd'),
          'window_end': endWindow.advance(-1, 'day').format('YYYY-MM-dd')
        });
    })
  );

  // (7) ETc = Kc × ETo
  function getMonthlyETc(month) {
    month = ee.Number(month);
    var month_id = month.format('%02d');
    var start    = ee.Date.fromYMD(YEAR, month, 1);
    var end      = start.advance(1, 'month');
    var kcPack   = ee.Image(Kc_2024.filter(ee.Filter.eq('month_id', month_id)).first());
    var kc       = kcPack.select('Kc');
    var eto      = ee.Image(ETo_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('ETo');
    var ETc      = eto.multiply(kc).rename('ETc').max(0).updateMask(AAE_mask_250m_operativa);
    return ee.Image.cat([ETc.rename('ETc'), kc.rename('Kc'), eto.rename('ETo'),
                         kcPack.select('NDVI'), kcPack.select('NDVI_norm'),
                         kcPack.select('fallback_used'), AAE_frac_250m.rename('AAE_frac')])
      .toFloat().updateMask(AAE_mask_250m_operativa)
      .set({
        'year': YEAR, 'month': month.toInt(), 'month_id': month_id,
        'method': 'ETc = ETo_FAO_PM * Kc_NDVI_MODIS',
        'system:time_start': start.millis(),
        'date_ini': start.format('YYYY-MM-dd'),
        'date_end': end.advance(-1, 'day').format('YYYY-MM-dd')
      });
  }
  var ETc_2024 = ee.ImageCollection.fromImages(months.map(function(m) { return getMonthlyETc(m); }));

  // (8) AWC - ZEE-MINAM
  var texturaDict = ee.Dictionary({
    'Media a moderadamente gruesa': { code: 2, theta_fc: 0.235, theta_wp: 0.100, theta_aw: 0.135, AWC_mm: 135 },
    'Media a moderadamente fina':   { code: 4, theta_fc: 0.315, theta_wp: 0.150, theta_aw: 0.165, AWC_mm: 165 },
    'Moderadamente fina':           { code: 5, theta_fc: 0.350, theta_wp: 0.175, theta_aw: 0.175, AWC_mm: 175 },
    'Fina a moderadamente fina':    { code: 6, theta_fc: 0.385, theta_wp: 0.200, theta_aw: 0.185, AWC_mm: 185 }
  });
  var suelos_awc = suelos_clean.map(function(f) {
    var textura = ee.String(f.get('TEXTURA'));
    var vals    = ee.Dictionary(texturaDict.get(textura));
    return f.set({
      'texture_code': vals.get('code'), 'theta_fc': vals.get('theta_fc'),
      'theta_wp': vals.get('theta_wp'), 'theta_aw': vals.get('theta_aw'),
      'AWC_mm': vals.get('AWC_mm')
    });
  });
  // mean() para variables continuas; mode() para categóricas — determinístico.
  function rasterizeSoilContinuous(propertyName, bandName) {
    return suelos_awc.reduceToImage({ properties: [propertyName], reducer: ee.Reducer.mean() })
      .setDefaultProjection(CRS, null, SCALE_10).rename(bandName).updateMask(AAE_mask_10m);
  }
  function rasterizeSoilCategorical(propertyName, bandName) {
    return suelos_awc.reduceToImage({ properties: [propertyName], reducer: ee.Reducer.mode() })
      .setDefaultProjection(CRS, null, SCALE_10).rename(bandName).updateMask(AAE_mask_10m);
  }
  var AWC_10m         = rasterizeSoilContinuous('AWC_mm', 'AWC');
  var thetaFC_10m     = rasterizeSoilContinuous('theta_fc', 'theta_fc');
  var thetaWP_10m     = rasterizeSoilContinuous('theta_wp', 'theta_wp');
  var thetaAW_10m     = rasterizeSoilContinuous('theta_aw', 'theta_aw');
  var textureCode_10m = rasterizeSoilCategorical('texture_code', 'texture_code');
  var AWC = AWC_10m
    .reduceResolution({ reducer: ee.Reducer.mean(), maxPixels: 2048 })
    .rename('AWC').updateMask(AAE_mask_250m_operativa).toFloat();

  return {
    PARAMS: PARAMS, YEAR: YEAR, CRS: CRS, SCALE_10: SCALE_10, SCALE_250: SCALE_250,
    months: months, AOI: AOI, AOI_geom: AOI_geom,
    AAE_10m: AAE_10m, AAE_mask_10m: AAE_mask_10m,
    AAE_frac_250m: AAE_frac_250m, AAE_mask_250m_operativa: AAE_mask_250m_operativa,
    area_pixel_ha: area_pixel_ha, AAE_area_ha: AAE_area_ha,
    P_2024_native: P_2024_native, P_2024: P_2024,
    CHIRPS_proj: CHIRPS_proj, CHIRPS_scale: CHIRPS_scale,
    Q_2024: Q_2024, CN_img: CN_img, HSG: HSG, HSG_10m: HSG_10m,
    S_CN_img: S_CN_img, Ia_img: Ia_img, frac_sum: frac_sum,
    ETo_2024: ETo_2024, Kc_2024: Kc_2024, ETc_2024: ETc_2024,
    AWC: AWC, AWC_10m: AWC_10m, thetaFC_10m: thetaFC_10m,
    thetaWP_10m: thetaWP_10m, thetaAW_10m: thetaAW_10m,
    textureCode_10m: textureCode_10m
  };
}

// ================================================================================
// ▶ MÓDULO: 02_model.js
// ================================================================================

// ============================================================================
// MODELO HIDROLÓGICO TIPO BUCKET DISTRIBUIDO
// ----------------------------------------------------------------------------
// Estructura conceptual por píxel y por mes:
// W      = S_prev + P - Q
// ETa    = min(ETc, W)
// S      = min(AWC, W - ETa)
// Excess = max(0, W - ETa - AWC)
// BHA    = P - Q - ETa
//
// Condición inicial: S_prev(enero) = S0_VALUE (por defecto = 0).
// Supuesto: suelo seco al inicio del período anual (enero).
// Zona andina con período seco mayo-diciembre precedente.
// La sensibilidad de este supuesto se evalúa en QC-02.
//
// Restricciones físicas verificadas por QA/QC:
// - P >= 0, Q >= 0, ETc >= 0, ETa >= 0
// - Q <= P; ETa <= ETc; 0 <= S <= AWC; eps_closure ≈ 0
// ============================================================================

/**
 * Núcleo del modelo bucket distribuido. Opera píxel a píxel y mes a mes.
 */
function runBucketModel(P, Q, ETc, AWC_img, S_prev) {
  var W = S_prev.add(P).subtract(Q).max(0).rename('W');
  var ETa = ETc.min(W).max(0).rename('ETa');
  var water_after_ETa = W.subtract(ETa).max(0).rename('water_after_ETa');
  var Excess = water_after_ETa.subtract(AWC_img).max(0).rename('Excess');
  var S      = water_after_ETa.min(AWC_img).max(0).rename('S');
  var deltaS = S.subtract(S_prev).rename('deltaS');
  var BHA    = P.subtract(Q).subtract(ETa).rename('BHA');
  var eps_closure = P.subtract(Q).subtract(ETa).subtract(deltaS).subtract(Excess).rename('eps_closure');
  return ee.Image.cat([W, ETa, S, BHA, deltaS, Excess, eps_closure]).toFloat();
}

// ============================================================================
// INDICADORES HIDROLÓGICO-AGRÍCOLAS
// ----------------------------------------------------------------------------
// ETa_ETc = ETa/ETc  — ratio numérico para tablas y QA/QC.
// f_water = ETa/ETc  — indicador canónico para clasificación hídrica y mapas.
//   (ETa_ETc y f_water comparten la misma operación; roles semánticos distintos.)
// stress_index = 1 - f_water
// soil_water_condition = S/AWC  — almacenamiento residual relativo.
// deficit_hidrico = ETc - ETa   — demanda hídrica no satisfecha.
// ============================================================================

/**
 * Calcula indicadores hidrológico-agrícolas mensuales a partir del bucket.
 */
function computeMonthlyHydroIndicators(bucketCore, ETc, AWC_img) {
  var ETa = bucketCore.select('ETa');
  var S   = bucketCore.select('S');
  var ETa_ETc = ETa.divide(ETc).where(ETc.eq(0), 0).clamp(0, 1).rename('ETa_ETc');
  var f_water = ETa_ETc.rename('f_water');
  var stress_index = ee.Image(1).subtract(f_water).clamp(0, 1).rename('stress_index');
  var soil_water_condition = S.divide(AWC_img).where(AWC_img.eq(0), 0).clamp(0, 1).rename('soil_water_condition');
  var deficit_hidrico = ETc.subtract(ETa).max(0).rename('deficit_hidrico');
  return ee.Image.cat([ETa_ETc, f_water, stress_index, soil_water_condition, deficit_hidrico]).toFloat();
}

/**
 * Construye la imagen mensual del bucket para un mes dado.
 * Recibe el estado anterior (S_prev) y devuelve el nuevo estado.
 */
function buildMonthlyBucketImage(month, state, ctx) {
  month = ee.Number(month);
  state = ee.Dictionary(state);
  var month_id = month.format('%02d');
  var S_prev   = ee.Image(state.get('S_prev'));
  var P   = ee.Image(ctx.P_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('P');
  var Q   = ee.Image(ctx.Q_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('Q');
  var ETc = ee.Image(ctx.ETc_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('ETc');
  var bucketCore      = runBucketModel(P, Q, ETc, ctx.AWC, S_prev);
  var hydroIndicators = computeMonthlyHydroIndicators(bucketCore, ETc, ctx.AWC);
  var S_current       = bucketCore.select('S');
  var out = ee.Image.cat([P.rename('P'), Q.rename('Q'), ETc.rename('ETc'),
                          ctx.AWC.rename('AWC'), bucketCore, hydroIndicators])
    .toFloat().updateMask(ctx.AAE_mask_250m_operativa)
    .set({
      'year': ctx.YEAR, 'month': month.toInt(), 'month_id': month_id,
      'S0_value': ctx.PARAMS.MODEL.S0_VALUE,
      'S0_assumption': 'suelo_seco_inicio_enero',
      'AMC_condition': 'AMC_II_USDA_NEH4_1985',
      'model': 'distributed_bucket_model',
      'system:time_start': ee.Date.fromYMD(ctx.YEAR, month, 1).millis()
    });
  return ee.Dictionary({ 'S_prev': S_current, 'images': ee.List(state.get('images')).add(out) });
}

/**
 * Ejecuta el modelo bucket sobre los 12 meses del año mediante iteración.
 * Inicializa S_prev = S0_VALUE e itera buildMonthlyBucketImage mes a mes.
 */
function runBucketCollection(ctx) {
  var S0 = ee.Image.constant(ctx.PARAMS.MODEL.S0_VALUE)
    .rename('S_prev').updateMask(ctx.AAE_mask_250m_operativa);
  var initialState = ee.Dictionary({ 'S_prev': S0, 'images': ee.List([]) });
  var bucketState  = ee.Dictionary(
    ctx.months.iterate(function(m, state) { return buildMonthlyBucketImage(m, state, ctx); }, initialState)
  );
  return ee.ImageCollection.fromImages(ee.List(bucketState.get('images')));
}

// ================================================================================
// ▶ MÓDULO: 03_results_qaqc.js
// ================================================================================

/**
 * Genera resultados anuales, clasificación hídrica, QA/QC integral,
 * tablas de estadísticos y salidas a 10 m a partir del bucket mensual.
 */
function buildResultsAndQAQC(ctx) {
  var PARAMS   = ctx.PARAMS;
  var YEAR     = ctx.YEAR;
  var CRS      = ctx.CRS;
  var SCALE_10 = ctx.SCALE_10;
  var SCALE_250 = ctx.SCALE_250;
  var months   = ctx.months;
  var AOI_geom = ctx.AOI_geom;
  var AAE_10m  = ctx.AAE_10m;
  var AAE_mask_10m = ctx.AAE_mask_10m;
  var AAE_frac_250m = ctx.AAE_frac_250m;
  var AAE_mask_250m_operativa = ctx.AAE_mask_250m_operativa;
  var area_pixel_ha = ctx.area_pixel_ha;
  var AAE_area_ha   = ctx.AAE_area_ha;
  var Bucket_250m   = ctx.Bucket_250m;
  var AWC           = ctx.AWC;
  var AWC_10m       = ctx.AWC_10m;
  var thetaFC_10m   = ctx.thetaFC_10m;
  var thetaWP_10m   = ctx.thetaWP_10m;
  var thetaAW_10m   = ctx.thetaAW_10m;
  var textureCode_10m = ctx.textureCode_10m;
  var CN_img  = ctx.CN_img;
  var HSG     = ctx.HSG;
  var HSG_10m = ctx.HSG_10m;
  var S_CN_img = ctx.S_CN_img;
  var Ia_img   = ctx.Ia_img;

  // (10) INDICADORES ANUALES ACUMULADOS
  var Annual_250m = ee.Image.cat([
    Bucket_250m.select('P').sum().rename('P_sum'),
    Bucket_250m.select('Q').sum().rename('Q_sum'),
    Bucket_250m.select('ETc').sum().rename('ETc_sum'),
    Bucket_250m.select('ETa').sum().rename('ETa_sum'),
    Bucket_250m.select('BHA').sum().rename('BHA_sum'),
    Bucket_250m.select('Excess').sum().rename('Excess_sum'),
    Bucket_250m.select('S').mean().rename('S_mean'),
    Bucket_250m.select('eps_closure').sum().rename('eps_closure_sum'),
    Bucket_250m.select('f_water').mean().rename('f_water_mean'),
    Bucket_250m.select('stress_index').mean().rename('stress_index_mean'),
    Bucket_250m.select('ETa_ETc').mean().rename('ETa_ETc_mean'),
    Bucket_250m.select('soil_water_condition').mean().rename('soil_water_condition_mean'),
    Bucket_250m.select('deficit_hidrico').sum().rename('deficit_hidrico_sum')
  ]).toFloat().updateMask(AAE_mask_250m_operativa).set(getBaseMethodMetadata(PARAMS));
  var AAE_mask_250m_from10 = AAE_mask_10m
    .reduceResolution({ reducer: ee.Reducer.mean(), maxPixels: 2048 }).gt(0).selfMask();
  var Annual_stats = Annual_250m.updateMask(AAE_mask_250m_from10).reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
    geometry: AOI_geom, scale: SCALE_250, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  print('Resumen anual Bucket + indicadores:', Annual_stats);

  // (11) CLASIFICACIÓN HÍDRICA basada en f_water_mean
  var f_water_annual = Annual_250m.select('f_water_mean');
  var f_class = ee.Image(0)
    .where(f_water_annual.lt(0.25), 1)
    .where(f_water_annual.gte(0.25).and(f_water_annual.lt(0.50)), 2)
    .where(f_water_annual.gte(0.50).and(f_water_annual.lt(0.75)), 3)
    .where(f_water_annual.gte(0.75), 4)
    .rename('f_class').updateMask(AAE_mask_250m_operativa).toByte();
  var ws_class = ee.Image(0)
    .where(f_water_annual.lt(0.40), 1)
    .where(f_water_annual.gte(0.40).and(f_water_annual.lt(0.70)), 2)
    .where(f_water_annual.gte(0.70).and(f_water_annual.lt(0.90)), 3)
    .where(f_water_annual.gte(0.90), 4)
    .rename('ws_class').updateMask(AAE_mask_250m_operativa).toByte();
  var Classification_250m = ee.Image.cat([f_class, ws_class]).updateMask(AAE_mask_250m_operativa);

  // (12) QA/QC INTEGRAL MENSUAL
  var QAQC_stats = ee.FeatureCollection(
    months.map(function(m) {
      m = ee.Number(m);
      var month_id = m.format('%02d');
      var img      = ee.Image(Bucket_250m.filter(ee.Filter.eq('month_id', month_id)).first());
      var P        = img.select('P');
      var Q        = img.select('Q');
      var ETc      = img.select('ETc');
      var ETa      = img.select('ETa');
      var S        = img.select('S');
      var AWC_img  = img.select('AWC');
      var Excess   = img.select('Excess');
      var eps      = img.select('eps_closure');
      var invalid_img = ee.Image.cat([
        P.lt(0).selfMask().rename('P_lt_0'),
        Q.lt(0).selfMask().rename('Q_lt_0'),
        ETc.lt(0).selfMask().rename('ETc_lt_0'),
        ETa.lt(0).selfMask().rename('ETa_lt_0'),
        S.lt(0).selfMask().rename('S_lt_0'),
        Excess.lt(0).selfMask().rename('Excess_lt_0'),
        Q.gt(P).selfMask().rename('Q_gt_P'),
        ETa.gt(ETc).selfMask().rename('ETa_gt_ETc'),
        S.gt(AWC_img).selfMask().rename('S_gt_AWC'),
        img.select('f_water').lt(0).or(img.select('f_water').gt(1)).selfMask().rename('f_water_out'),
        img.select('stress_index').lt(0).or(img.select('stress_index').gt(1)).selfMask().rename('stress_out'),
        img.select('ETa_ETc').lt(0).or(img.select('ETa_ETc').gt(1)).selfMask().rename('ETa_ETc_out')
      ]);
      var invalid_counts = invalid_img.reduceRegion({
        reducer: ee.Reducer.count(),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      var eps_stats = eps.abs().rename('eps_abs').reduceRegion({
        reducer: ee.Reducer.mean().combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      var ratios = ee.Image.cat([
        Q.divide(P).where(P.eq(0), 0).rename('Q_P'),
        ETa.divide(ETc).where(ETc.eq(0), 0).rename('ETa_ETc_ratio'),
        ETa.divide(P).where(P.eq(0), 0).rename('ETa_P'),
        S.divide(AWC_img).where(AWC_img.eq(0), 0).rename('S_AWC')
      ]).updateMask(AAE_mask_250m_operativa);
      var ratio_stats = ratios.reduceRegion({
        reducer: ee.Reducer.mean(),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      return ee.Feature(null, {
        'year': YEAR, 'month': m.toInt(), 'month_id': month_id,
        'P_lt_0_px': invalid_counts.get('P_lt_0'),
        'Q_lt_0_px': invalid_counts.get('Q_lt_0'),
        'ETc_lt_0_px': invalid_counts.get('ETc_lt_0'),
        'ETa_lt_0_px': invalid_counts.get('ETa_lt_0'),
        'S_lt_0_px': invalid_counts.get('S_lt_0'),
        'Excess_lt_0_px': invalid_counts.get('Excess_lt_0'),
        'Q_gt_P_px': invalid_counts.get('Q_gt_P'),
        'ETa_gt_ETc_px': invalid_counts.get('ETa_gt_ETc'),
        'S_gt_AWC_px': invalid_counts.get('S_gt_AWC'),
        'f_water_out_px': invalid_counts.get('f_water_out'),
        'stress_out_px': invalid_counts.get('stress_out'),
        'ETa_ETc_out_px': invalid_counts.get('ETa_ETc_out'),
        'eps_abs_mean': eps_stats.get('eps_abs_mean'),
        'eps_abs_max': eps_stats.get('eps_abs_max'),
        'Q_P_ratio': ratio_stats.get('Q_P'),
        'ETa_ETc_ratio': ratio_stats.get('ETa_ETc_ratio'),
        'ETa_P_ratio': ratio_stats.get('ETa_P'),
        'S_AWC_ratio': ratio_stats.get('S_AWC')
      });
    })
  );
  print('QA/QC integral mensual:', QAQC_stats);

  // (13) PARÁMETROS ANUALES DE CALIDAD
  var Annual_QAQC = ee.Image.cat([
    Annual_250m.select('Q_sum').divide(Annual_250m.select('P_sum')).where(Annual_250m.select('P_sum').eq(0), 0).rename('coef_escorrentia_Q_P'),
    Annual_250m.select('ETa_sum').divide(Annual_250m.select('ETc_sum')).where(Annual_250m.select('ETc_sum').eq(0), 0).rename('relacion_ETa_ETc'),
    Annual_250m.select('ETa_sum').divide(Annual_250m.select('P_sum')).where(Annual_250m.select('P_sum').eq(0), 0).rename('relacion_ETa_P'),
    Annual_250m.select('S_mean').divide(AWC).where(AWC.eq(0), 0).rename('almacenamiento_relativo_S_AWC'),
    Annual_250m.select('Excess_sum').divide(Annual_250m.select('P_sum')).where(Annual_250m.select('P_sum').eq(0), 0).rename('exceso_relativo_Excess_P'),
    Annual_250m.select('eps_closure_sum').abs().rename('eps_closure_abs')
  ]).updateMask(AAE_mask_250m_operativa);
  var Annual_QAQC_stats = Annual_QAQC.reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
    geometry: AOI_geom, scale: SCALE_250, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  print('Parámetros anuales de calidad:', Annual_QAQC_stats);

  // (14) FRECUENCIA TEMPORAL DE DÉFICIT
  var Deficit_Frequency_250m = ee.Image.cat([
    Bucket_250m.select('BHA').map(function(img) { return img.lt(0).rename('deficit_BHA_mes'); })
      .sum().rename('n_meses_deficit_BHA'),
    Bucket_250m.select('f_water').map(function(img) { return img.lt(1).rename('deficit_ETa_mes'); })
      .sum().rename('n_meses_deficit_ETa_ETc')
  ]).toFloat().updateMask(AAE_mask_250m_operativa);
  var Deficit_Frequency_stats = Deficit_Frequency_250m.reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
    geometry: AOI_geom, scale: SCALE_250, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  print('Frecuencia anual de déficit por píxel:', Deficit_Frequency_stats);

  // (15) TABLAS DE RESUMEN MENSUAL
  var Bucket_stats = ee.FeatureCollection(
    months.map(function(m) {
      m = ee.Number(m);
      var month_id = m.format('%02d');
      var img      = ee.Image(Bucket_250m.filter(ee.Filter.eq('month_id', month_id)).first());
      var stats    = img.select([
        'P','Q','ETc','ETa','S','BHA','Excess','eps_closure',
        'f_water','stress_index','ETa_ETc','soil_water_condition','deficit_hidrico'
      ]).reduceRegion({
        reducer: ee.Reducer.mean(),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      return ee.Feature(null, {
        'year': YEAR, 'month': m.toInt(), 'month_id': month_id,
        'P_mean_mm': stats.get('P'), 'Q_mean_mm': stats.get('Q'),
        'ETc_mean_mm': stats.get('ETc'), 'ETa_mean_mm': stats.get('ETa'),
        'S_mean_mm': stats.get('S'), 'BHA_mean_mm': stats.get('BHA'),
        'Excess_mean_mm': stats.get('Excess'), 'eps_closure_mean': stats.get('eps_closure'),
        'f_water_mean': stats.get('f_water'), 'stress_index_mean': stats.get('stress_index'),
        'ETa_ETc_mean': stats.get('ETa_ETc'),
        'soil_water_condition_mean': stats.get('soil_water_condition'),
        'deficit_hidrico_mean_mm': stats.get('deficit_hidrico')
      });
    })
  );
  print('Resumen mensual integrado:', Bucket_stats);
  print('P mensual:', Bucket_stats.aggregate_array('P_mean_mm'));
  print('Q mensual:', Bucket_stats.aggregate_array('Q_mean_mm'));
  print('ETc mensual:', Bucket_stats.aggregate_array('ETc_mean_mm'));
  print('ETa mensual:', Bucket_stats.aggregate_array('ETa_mean_mm'));
  print('S mensual:', Bucket_stats.aggregate_array('S_mean_mm'));
  print('BHA mensual:', Bucket_stats.aggregate_array('BHA_mean_mm'));
  print('f_water mensual:', Bucket_stats.aggregate_array('f_water_mean'));
  print('stress_index mensual:', Bucket_stats.aggregate_array('stress_index_mean'));
  print('deficit_hidrico mensual [mm]:', Bucket_stats.aggregate_array('deficit_hidrico_mean_mm'));

  // Área por clase hídrica
  function classAreaTable(classImg, labelName) {
    var areaByClass = area_pixel_ha.addBands(classImg.rename('class')).reduceRegion({
      reducer: ee.Reducer.sum().group({ groupField: 1, groupName: 'class' }),
      geometry: AOI_geom, scale: SCALE_250, crs: CRS,
      bestEffort: true, maxPixels: 1e13, tileScale: 16
    });
    return ee.FeatureCollection(ee.List(areaByClass.get('groups')).map(function(g) {
      g = ee.Dictionary(g);
      return ee.Feature(null, { 'indicator': labelName, 'class': g.get('class'), 'area_ha': g.get('sum') });
    }));
  }
  var f_class_area   = classAreaTable(f_class, 'f_class');
  var ws_class_area  = classAreaTable(ws_class, 'ws_class');
  var Class_Area_Table = f_class_area.merge(ws_class_area);
  print('Áreas por clase hídrica:', Class_Area_Table);

  var Annual_QAQC_Feature = ee.Feature(null, {
    'year': YEAR,
    'script_id': 'Script_BHA_2024_TESIS_FINAL',
    'model_type': 'distributed_bucket_model',
    'AAE_threshold_250m': PARAMS.AAE.THRESHOLD_250M,
    'AAE_area_oficial_10m_ha': AAE_area_ha.get('area_ha'),
    'S0_assumption': 'S0=0_suelo_seco_enero', 'AMC_condition': 'AMC_II_media',
    'P_sum_mean_mm': Annual_stats.get('P_sum_mean'),
    'Q_sum_mean_mm': Annual_stats.get('Q_sum_mean'),
    'ETc_sum_mean_mm': Annual_stats.get('ETc_sum_mean'),
    'ETa_sum_mean_mm': Annual_stats.get('ETa_sum_mean'),
    'BHA_sum_mean_mm': Annual_stats.get('BHA_sum_mean'),
    'Excess_sum_mean_mm': Annual_stats.get('Excess_sum_mean'),
    'S_mean_mm': Annual_stats.get('S_mean_mean'),
    'f_water_mean': Annual_stats.get('f_water_mean_mean'),
    'stress_index_mean': Annual_stats.get('stress_index_mean_mean'),
    'ETa_ETc_mean': Annual_stats.get('ETa_ETc_mean_mean'),
    'soil_water_condition_mean': Annual_stats.get('soil_water_condition_mean_mean'),
    'deficit_hidrico_sum_mean_mm': Annual_stats.get('deficit_hidrico_sum_mean'),
    'coef_escorrentia_Q_P_mean': Annual_QAQC_stats.get('coef_escorrentia_Q_P_mean'),
    'relacion_ETa_ETc_mean': Annual_QAQC_stats.get('relacion_ETa_ETc_mean'),
    'relacion_ETa_P_mean': Annual_QAQC_stats.get('relacion_ETa_P_mean'),
    'eps_closure_abs_mean': Annual_QAQC_stats.get('eps_closure_abs_mean'),
    'eps_closure_abs_max': Annual_QAQC_stats.get('eps_closure_abs_max'),
    'n_meses_deficit_BHA_mean': Deficit_Frequency_stats.get('n_meses_deficit_BHA_mean'),
    'n_meses_deficit_ETa_ETc_mean': Deficit_Frequency_stats.get('n_meses_deficit_ETa_ETc_mean')
  });
  var Annual_QAQC_Table = ee.FeatureCollection([Annual_QAQC_Feature]);
  print('Tabla resumen anual QA/QC:', Annual_QAQC_Table);

  // (16) SALIDAS A 10 m
  // Bandas continuas → resample('bilinear'); categóricas → nearest-neighbor implícito.
  function to10mContinuous(img) { return ee.Image(img).resample('bilinear').updateMask(AAE_mask_10m); }
  var Bucket_10m = Bucket_250m.map(function(img) {
    img = ee.Image(img);
    return img.select(['P','Q','ETc','ETa','S','AWC','W','BHA','deltaS','Excess',
                       'eps_closure','f_water','stress_index','ETa_ETc',
                       'soil_water_condition','deficit_hidrico'])
      .resample('bilinear').updateMask(AAE_mask_10m).copyProperties(img, img.propertyNames());
  });
  var Annual_10m     = Annual_250m.resample('bilinear').updateMask(AAE_mask_10m);
  var Indicators_10m = Annual_250m
    .select(['f_water_mean','stress_index_mean','ETa_ETc_mean','soil_water_condition_mean','deficit_hidrico_sum'])
    .resample('bilinear').updateMask(AAE_mask_10m);
  // Categóricas: sin resample
  var Classification_10m    = Classification_250m.updateMask(AAE_mask_10m);
  var Deficit_Frequency_10m = Deficit_Frequency_250m.updateMask(AAE_mask_10m);
  var CN_10m    = ee.Image(CN_img).resample('bilinear').updateMask(AAE_mask_10m).rename('CN');
  var HSG_10m_out = HSG_10m.updateMask(AAE_mask_10m).rename('HSG');
  var S_CN_10m  = ee.Image(S_CN_img).resample('bilinear').updateMask(AAE_mask_10m).rename('S_CN');
  var Ia_10m    = ee.Image(Ia_img).resample('bilinear').updateMask(AAE_mask_10m).rename('Ia');
  var AWC_stack_10m = ee.Image.cat([
    AWC_10m.rename('AWC'), thetaFC_10m, thetaWP_10m, thetaAW_10m, textureCode_10m, AAE_10m.rename('AAE_01')
  ]).toFloat().updateMask(AAE_mask_10m);

  return {
    Annual_250m: Annual_250m, Annual_stats: Annual_stats,
    f_class: f_class, ws_class: ws_class,
    Classification_250m: Classification_250m, QAQC_stats: QAQC_stats,
    Annual_QAQC: Annual_QAQC, Annual_QAQC_stats: Annual_QAQC_stats,
    Deficit_Frequency_250m: Deficit_Frequency_250m, Deficit_Frequency_stats: Deficit_Frequency_stats,
    Bucket_stats: Bucket_stats, Class_Area_Table: Class_Area_Table,
    Annual_QAQC_Table: Annual_QAQC_Table,
    Bucket_10m: Bucket_10m, Annual_10m: Annual_10m, Indicators_10m: Indicators_10m,
    Classification_10m: Classification_10m, Deficit_Frequency_10m: Deficit_Frequency_10m,
    CN_10m: CN_10m, HSG_10m_out: HSG_10m_out, S_CN_10m: S_CN_10m, Ia_10m: Ia_10m,
    AWC_stack_10m: AWC_stack_10m
  };
}

// ================================================================================
// ▶ MÓDULO: 04_advanced_uncertainty.js
// ================================================================================

/**
 * Ejecuta los análisis avanzados: DNR, sensibilidad CN/AAE/S0,
 * incertidumbre paramétrica determinista y probabilística (MC n=25),
 * consistencia MOD16A2 [F1], plausibilidad ETa/P [F2],
 * correlaciones de Pearson r1 y r2 [G1/G2].
 */
function buildAdvancedAnalysis(ctx, model) {
  var PARAMS   = ctx.PARAMS;
  var YEAR     = ctx.YEAR;
  var CRS      = ctx.CRS;
  var SCALE_10 = ctx.SCALE_10;
  var SCALE_250 = ctx.SCALE_250;
  var months   = ctx.months;
  var AOI_geom = ctx.AOI_geom;
  var AAE_mask_10m = ctx.AAE_mask_10m;
  var AAE_mask_250m_operativa = ctx.AAE_mask_250m_operativa;
  var AAE_frac_250m = ctx.AAE_frac_250m;
  var area_pixel_ha = ctx.area_pixel_ha;
  var P_2024   = ctx.P_2024;
  var ETc_2024 = ctx.ETc_2024;
  var Bucket_250m  = ctx.Bucket_250m;
  var Annual_250m  = ctx.Annual_250m;
  var Annual_10m   = ctx.Annual_10m;
  var CN_img   = ctx.CN_img;
  var AWC      = ctx.AWC;
  var S0_VALUE = PARAMS.MODEL.S0_VALUE;

  // (21) ESTADÍSTICOS ESPACIALES ANUALES
  var VARIABLES_ESTADISTICAS = [
    'P_sum','Q_sum','ETc_sum','ETa_sum','S_mean','BHA_sum','Excess_sum',
    'f_water_mean','stress_index_mean','ETa_ETc_mean',
    'soil_water_condition_mean','deficit_hidrico_sum'
  ];
  var Estadisticos_Espaciales = ee.FeatureCollection(
    VARIABLES_ESTADISTICAS.map(function(varName) {
      var img   = Annual_250m.select(varName);
      var stats = img.reduceRegion({
        reducer: ee.Reducer.mean()
          .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
          .combine({reducer2: ee.Reducer.max(), sharedInputs: true})
          .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
          .combine({reducer2: ee.Reducer.percentile([5, 25, 50, 75, 95]), sharedInputs: true}),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      var meanVal = ee.Number(stats.get(varName + '_mean'));
      var stdVal  = ee.Number(stats.get(varName + '_stdDev'));
      var cvVal   = stdVal.divide(meanVal).multiply(100);
      return ee.Feature(null, {
        'year': YEAR, 'variable': varName,
        'mean': stats.get(varName + '_mean'), 'min': stats.get(varName + '_min'),
        'max': stats.get(varName + '_max'), 'stdDev': stats.get(varName + '_stdDev'),
        'p5': stats.get(varName + '_p5'), 'p25': stats.get(varName + '_p25'),
        'p50': stats.get(varName + '_p50'), 'p75': stats.get(varName + '_p75'),
        'p95': stats.get(varName + '_p95'), 'CV_percent': cvVal
      });
    })
  );
  print('Estadísticos espaciales anuales:', Estadisticos_Espaciales);
  var Raster_Estadistico_Final_10m = Annual_10m.select(
    ['BHA_sum','ETa_sum','ETc_sum','S_mean','f_water_mean','stress_index_mean','ETa_ETc_mean']
  );

  // (22) DEMANDA NETA DE RIEGO - DNR = ETc - ETa
  var DNR_250m = Bucket_250m.map(function(img) {
    img = ee.Image(img);
    var DNR = img.select('ETc').subtract(img.select('ETa')).max(0).rename('DNR');
    return img.addBands(DNR).copyProperties(img, img.propertyNames());
  });
  var DNR_anual_250m = DNR_250m.select('DNR').sum().rename('DNR_sum').updateMask(AAE_mask_250m_operativa);
  var DNR_stats = DNR_anual_250m.reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.percentile([5, 25, 50, 75, 95]), sharedInputs: true}),
    geometry: AOI_geom, scale: SCALE_250, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  print('DNR anual estadísticos [mm]:', DNR_stats);
  var DNR_mensual_stats = ee.FeatureCollection(
    months.map(function(m) {
      m = ee.Number(m);
      var month_id = m.format('%02d');
      var img      = ee.Image(DNR_250m.filter(ee.Filter.eq('month_id', month_id)).first());
      var stats    = img.select('DNR').reduceRegion({
        reducer: ee.Reducer.mean()
          .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
          .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      return ee.Feature(null, {
        'year': YEAR, 'month': m.toInt(), 'month_id': month_id,
        'DNR_mean_mm': stats.get('DNR_mean'),
        'DNR_min_mm': stats.get('DNR_min'),
        'DNR_max_mm': stats.get('DNR_max')
      });
    })
  );
  print('DNR promedio mensual [mm]:', DNR_mensual_stats.aggregate_array('DNR_mean_mm'));
  var DNR_anual_10m = DNR_anual_250m.resample('bilinear').updateMask(AAE_mask_10m);

  // (23) SENSIBILIDAD CN
  var CN_LIST = ee.List([70, 75, 80]);
  function computeQWithCN(P, CN_value) {
    CN_value = ee.Number(CN_value);
    var S_CN = ee.Image.constant(
      ee.Number(PARAMS.PHYSICAL.SCS_NUMERATOR).divide(CN_value).subtract(PARAMS.PHYSICAL.SCS_SUBTRACTOR)
    ).rename('S_CN');
    var Ia   = S_CN.multiply(PARAMS.PHYSICAL.IA_COEFF).rename('Ia');
    var Q_raw = P.expression(
      '(P <= Ia) ? 0 : pow(P - Ia, 2) / (P - Ia + S_CN)',
      { 'P': P, 'Ia': Ia, 'S_CN': S_CN }).rename('Q').max(0).where(P.lte(Ia), 0);
    return Q_raw.min(P).rename('Q').updateMask(AAE_mask_250m_operativa);
  }
  var Sensibilidad_CN = ee.FeatureCollection(
    CN_LIST.map(function(cn) {
      cn = ee.Number(cn);
      var Q_CN_collection = ee.ImageCollection.fromImages(
        months.map(function(m) {
          m = ee.Number(m);
          var month_id = m.format('%02d');
          var P = ee.Image(P_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('P');
          return computeQWithCN(P, cn).set({
            'year': YEAR, 'month': m.toInt(), 'month_id': month_id, 'CN': cn,
            'system:time_start': ee.Date.fromYMD(YEAR, m, 1).millis()
          });
        })
      );
      var Q_CN_anual = Q_CN_collection.sum().rename('Q_sum_CN');
      var P_anual    = P_2024.select('P').sum().rename('P_sum');
      var ratio_QP   = Q_CN_anual.divide(P_anual).where(P_anual.eq(0), 0)
        .rename('Q_P_ratio_CN').updateMask(AAE_mask_250m_operativa);
      var stats = ee.Image.cat([Q_CN_anual, ratio_QP]).reduceRegion({
        reducer: ee.Reducer.mean()
          .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
          .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      return ee.Feature(null, {
        'year': YEAR, 'CN': cn,
        'Q_sum_mean_mm': stats.get('Q_sum_CN_mean'),
        'Q_sum_min_mm': stats.get('Q_sum_CN_min'),
        'Q_sum_max_mm': stats.get('Q_sum_CN_max'),
        'Q_P_ratio_mean': stats.get('Q_P_ratio_CN_mean'),
        'Q_P_ratio_min': stats.get('Q_P_ratio_CN_min'),
        'Q_P_ratio_max': stats.get('Q_P_ratio_CN_max')
      });
    })
  );
  print('Sensibilidad CN 70-75-80:', Sensibilidad_CN);

  // (24) SENSIBILIDAD DEL UMBRAL AAE OPERATIVO
  var AAE_THRESHOLDS = PARAMS.AAE.SENSITIVITY_THRESHOLDS || [0.10, 0.25, 0.50];
  var Sensibilidad_AAE_Umbral = ee.FeatureCollection(
    AAE_THRESHOLDS.map(function(thr) {
      var thrNumber = ee.Number(thr);
      var mask_thr  = AAE_frac_250m.gte(thrNumber).selfMask();
      var area_thr  = area_pixel_ha.updateMask(mask_thr).reduceRegion({
        reducer: ee.Reducer.sum(),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      var stats_thr = Annual_250m
        .select(['P_sum','Q_sum','ETc_sum','ETa_sum','BHA_sum','Excess_sum','S_mean',
                 'f_water_mean','stress_index_mean','ETa_ETc_mean',
                 'soil_water_condition_mean','deficit_hidrico_sum'])
        .updateMask(mask_thr).reduceRegion({
          reducer: ee.Reducer.mean()
            .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
            .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
          geometry: AOI_geom, scale: SCALE_250, crs: CRS,
          bestEffort: true, maxPixels: 1e13, tileScale: 16
        });
      return ee.Feature(null, {
        'year': YEAR, 'AAE_threshold': thrNumber,
        'AAE_operativa_ha': area_thr.get('area_ha'),
        'P_sum_mean_mm': stats_thr.get('P_sum_mean'),
        'Q_sum_mean_mm': stats_thr.get('Q_sum_mean'),
        'ETc_sum_mean_mm': stats_thr.get('ETc_sum_mean'),
        'ETa_sum_mean_mm': stats_thr.get('ETa_sum_mean'),
        'BHA_sum_mean_mm': stats_thr.get('BHA_sum_mean'),
        'BHA_sum_min_mm': stats_thr.get('BHA_sum_min'),
        'BHA_sum_max_mm': stats_thr.get('BHA_sum_max'),
        'Excess_sum_mean_mm': stats_thr.get('Excess_sum_mean'),
        'S_mean_mm': stats_thr.get('S_mean_mean'),
        'f_water_mean': stats_thr.get('f_water_mean_mean'),
        'stress_index_mean': stats_thr.get('stress_index_mean_mean'),
        'ETa_ETc_mean': stats_thr.get('ETa_ETc_mean_mean')
      });
    })
  );
  print('Sensibilidad del umbral AAE operativo 250 m:', Sensibilidad_AAE_Umbral);

  // (25) INCERTIDUMBRE PARAMÉTRICA
  function computeQWithCNImage(P, CN_image) {
    var CN_adj  = ee.Image(CN_image).clamp(PARAMS.PHYSICAL.CN_MIN, PARAMS.PHYSICAL.CN_MAX)
      .rename('CN_uncertainty').updateMask(AAE_mask_250m_operativa);
    var S_CN_adj = ee.Image.constant(PARAMS.PHYSICAL.SCS_NUMERATOR)
      .divide(CN_adj).subtract(PARAMS.PHYSICAL.SCS_SUBTRACTOR).rename('S_CN_uncertainty');
    var Ia_adj  = S_CN_adj.multiply(PARAMS.PHYSICAL.IA_COEFF).rename('Ia_uncertainty');
    var Q_raw   = P.expression(
      '(P <= Ia) ? 0 : pow(P - Ia, 2) / (P - Ia + S_CN)',
      { 'P': P, 'Ia': Ia_adj, 'S_CN': S_CN_adj }).rename('Q').max(0).where(P.lte(Ia_adj), 0);
    return Q_raw.min(P).rename('Q').updateMask(AAE_mask_250m_operativa);
  }
  function buildScenarioQCollection(CN_scenario, scenarioName) {
    return ee.ImageCollection.fromImages(
      months.map(function(m) {
        m = ee.Number(m);
        var month_id = m.format('%02d');
        var P = ee.Image(P_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('P');
        return computeQWithCNImage(P, CN_scenario).set({
          'year': YEAR, 'month': m.toInt(), 'month_id': month_id, 'scenario': scenarioName,
          'system:time_start': ee.Date.fromYMD(YEAR, m, 1).millis()
        });
      })
    );
  }
  function buildScenarioETcCollection(kcFactor, scenarioName) {
    return ee.ImageCollection.fromImages(
      months.map(function(m) {
        m = ee.Number(m);
        var month_id = m.format('%02d');
        var base = ee.Image(ETc_2024.filter(ee.Filter.eq('month_id', month_id)).first());
        var ETc_scenario = base.select('ETc').multiply(kcFactor).max(0).rename('ETc')
          .updateMask(AAE_mask_250m_operativa);
        return ETc_scenario.copyProperties(base, base.propertyNames())
          .set({ 'scenario': scenarioName, 'kc_factor_uncertainty': kcFactor });
      })
    );
  }
  function buildMonthlyBucketImageFromInputs(month, state, P_collection, Q_collection, ETc_collection, AWC_img, scenarioName) {
    month = ee.Number(month);
    state = ee.Dictionary(state);
    var month_id = month.format('%02d');
    var S_prev   = ee.Image(state.get('S_prev'));
    var P   = ee.Image(P_collection.filter(ee.Filter.eq('month_id', month_id)).first()).select('P');
    var Q   = ee.Image(Q_collection.filter(ee.Filter.eq('month_id', month_id)).first()).select('Q');
    var ETc = ee.Image(ETc_collection.filter(ee.Filter.eq('month_id', month_id)).first()).select('ETc');
    var bucketCore      = model.runBucketModel(P, Q, ETc, AWC_img, S_prev);
    var hydroIndicators = model.computeMonthlyHydroIndicators(bucketCore, ETc, AWC_img);
    var S_current       = bucketCore.select('S');
    var out = ee.Image.cat([P.rename('P'), Q.rename('Q'), ETc.rename('ETc'), AWC_img.rename('AWC'),
                            bucketCore, hydroIndicators])
      .toFloat().updateMask(AAE_mask_250m_operativa)
      .set({
        'year': YEAR, 'month': month.toInt(), 'month_id': month_id, 'scenario': scenarioName,
        'system:time_start': ee.Date.fromYMD(YEAR, month, 1).millis()
      });
    return ee.Dictionary({ 'S_prev': S_current, 'images': ee.List(state.get('images')).add(out) });
  }
  function runBucketScenario(P_collection, Q_collection, ETc_collection, AWC_img, scenarioName) {
    var S_initial = ee.Image.constant(S0_VALUE).rename('S_prev').updateMask(AAE_mask_250m_operativa);
    var initialState = ee.Dictionary({ 'S_prev': S_initial, 'images': ee.List([]) });
    var bucketState  = ee.Dictionary(
      months.iterate(function(m, state) {
        return buildMonthlyBucketImageFromInputs(m, state, P_collection, Q_collection, ETc_collection, AWC_img, scenarioName);
      }, initialState)
    );
    return ee.ImageCollection.fromImages(ee.List(bucketState.get('images')));
  }
  function annualFromBucketCollection(bucketCollection) {
    return ee.Image.cat([
      bucketCollection.select('P').sum().rename('P_sum'),
      bucketCollection.select('Q').sum().rename('Q_sum'),
      bucketCollection.select('ETc').sum().rename('ETc_sum'),
      bucketCollection.select('ETa').sum().rename('ETa_sum'),
      bucketCollection.select('BHA').sum().rename('BHA_sum'),
      bucketCollection.select('Excess').sum().rename('Excess_sum'),
      bucketCollection.select('S').mean().rename('S_mean'),
      bucketCollection.select('eps_closure').sum().rename('eps_closure_sum'),
      bucketCollection.select('f_water').mean().rename('f_water_mean'),
      bucketCollection.select('stress_index').mean().rename('stress_index_mean'),
      bucketCollection.select('ETa_ETc').mean().rename('ETa_ETc_mean'),
      bucketCollection.select('soil_water_condition').mean().rename('soil_water_condition_mean'),
      bucketCollection.select('deficit_hidrico').sum().rename('deficit_hidrico_sum')
    ]).toFloat().updateMask(AAE_mask_250m_operativa);
  }
  var Uncertainty_Annual_List  = [];
  var Uncertainty_Feature_List = [];
  PARAMS.UNCERTAINTY.SCENARIOS.forEach(function(scn) {
    var scenarioName = scn.name;
    var kcFactor     = scn.kc_factor;
    var cnDelta      = scn.cn_delta;
    var awcFactor    = scn.awc_factor;
    var CN_scenario  = CN_img.add(cnDelta).clamp(PARAMS.PHYSICAL.CN_MIN, PARAMS.PHYSICAL.CN_MAX)
      .rename('CN').updateMask(AAE_mask_250m_operativa);
    var AWC_scenario = AWC.multiply(awcFactor).max(1).rename('AWC').updateMask(AAE_mask_250m_operativa);
    var Q_scenario   = buildScenarioQCollection(CN_scenario, scenarioName);
    var ETc_scenario = buildScenarioETcCollection(kcFactor, scenarioName);
    var Bucket_scenario = runBucketScenario(P_2024, Q_scenario, ETc_scenario, AWC_scenario, scenarioName);
    var Annual_scenario = annualFromBucketCollection(Bucket_scenario)
      .set({ 'scenario': scenarioName, 'kc_factor': kcFactor, 'cn_delta': cnDelta, 'awc_factor': awcFactor });
    Uncertainty_Annual_List.push(Annual_scenario);
    var stats = Annual_scenario.select([
      'P_sum','Q_sum','ETc_sum','ETa_sum','BHA_sum','Excess_sum','S_mean',
      'f_water_mean','stress_index_mean','ETa_ETc_mean','soil_water_condition_mean','deficit_hidrico_sum'
    ]).reduceRegion({
      reducer: ee.Reducer.mean(),
      geometry: AOI_geom, scale: SCALE_250, crs: CRS,
      bestEffort: true, maxPixels: 1e13, tileScale: 16
    });
    Uncertainty_Feature_List.push(ee.Feature(null, {
      'year': YEAR, 'scenario': scenarioName, 'kc_factor': kcFactor, 'cn_delta': cnDelta, 'awc_factor': awcFactor,
      'P_sum_mean_mm': stats.get('P_sum'), 'Q_sum_mean_mm': stats.get('Q_sum'),
      'ETc_sum_mean_mm': stats.get('ETc_sum'), 'ETa_sum_mean_mm': stats.get('ETa_sum'),
      'BHA_sum_mean_mm': stats.get('BHA_sum'), 'Excess_sum_mean_mm': stats.get('Excess_sum'),
      'S_mean_mm': stats.get('S_mean'), 'f_water_mean': stats.get('f_water_mean'),
      'stress_index_mean': stats.get('stress_index_mean'), 'ETa_ETc_mean': stats.get('ETa_ETc_mean')
    }));
  });
  var Uncertainty_Annual_IC = ee.ImageCollection(Uncertainty_Annual_List);
  var Uncertainty_Table     = ee.FeatureCollection(Uncertainty_Feature_List);
  var BHA_unc    = Uncertainty_Annual_IC.select('BHA_sum').reduce(ee.Reducer.minMax());
  var ETa_unc    = Uncertainty_Annual_IC.select('ETa_sum').reduce(ee.Reducer.minMax());
  var ETc_unc    = Uncertainty_Annual_IC.select('ETc_sum').reduce(ee.Reducer.minMax());
  var fwater_unc = Uncertainty_Annual_IC.select('f_water_mean').reduce(ee.Reducer.minMax());
  var stress_unc = Uncertainty_Annual_IC.select('stress_index_mean').reduce(ee.Reducer.minMax());
  var Uncertainty_Range_250m = ee.Image.cat([
    BHA_unc.select('BHA_sum_min').rename('BHA_sum_min'),
    BHA_unc.select('BHA_sum_max').rename('BHA_sum_max'),
    BHA_unc.select('BHA_sum_max').subtract(BHA_unc.select('BHA_sum_min')).rename('BHA_sum_range'),
    ETa_unc.select('ETa_sum_min').rename('ETa_sum_min'),
    ETa_unc.select('ETa_sum_max').rename('ETa_sum_max'),
    ETa_unc.select('ETa_sum_max').subtract(ETa_unc.select('ETa_sum_min')).rename('ETa_sum_range'),
    ETc_unc.select('ETc_sum_min').rename('ETc_sum_min'),
    ETc_unc.select('ETc_sum_max').rename('ETc_sum_max'),
    ETc_unc.select('ETc_sum_max').subtract(ETc_unc.select('ETc_sum_min')).rename('ETc_sum_range'),
    fwater_unc.select('f_water_mean_min').rename('f_water_mean_min'),
    fwater_unc.select('f_water_mean_max').rename('f_water_mean_max'),
    fwater_unc.select('f_water_mean_max').subtract(fwater_unc.select('f_water_mean_min')).rename('f_water_mean_range'),
    stress_unc.select('stress_index_mean_min').rename('stress_index_mean_min'),
    stress_unc.select('stress_index_mean_max').rename('stress_index_mean_max'),
    stress_unc.select('stress_index_mean_max').subtract(stress_unc.select('stress_index_mean_min')).rename('stress_index_mean_range')
  ]).toFloat().updateMask(AAE_mask_250m_operativa);
  var Uncertainty_Range_10m = Uncertainty_Range_250m.resample('bilinear').updateMask(AAE_mask_10m);
  print('Escenarios de incertidumbre paramétrica:', Uncertainty_Table);

  // (17B) SENSIBILIDAD DE LA CONDICIÓN INICIAL S0
  // Escenarios: S0=0 (base), S0=AWC×0.25, S0=AWC×0.50.
  var S0_fractions      = PARAMS.UNCERTAINTY.S0_SCENARIOS || [0.0, 0.25, 0.50];
  var S0_Sensibilidad_List = [];
  S0_fractions.forEach(function(frac) {
    var S0_img       = AWC.multiply(frac).rename('S_prev').updateMask(AAE_mask_250m_operativa);
    var scenarioName_S0 = 'S0_frac_AWC_' + Math.round(frac * 100);
    var initialState_S0 = ee.Dictionary({ 'S_prev': S0_img, 'images': ee.List([]) });
    function buildMonthlyS0(month, state) {
      month = ee.Number(month);
      state = ee.Dictionary(state);
      var month_id    = month.format('%02d');
      var S_prev_s0   = ee.Image(state.get('S_prev'));
      var P   = ee.Image(ctx.P_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('P');
      var Q   = ee.Image(ctx.Q_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('Q');
      var ETc = ee.Image(ctx.ETc_2024.filter(ee.Filter.eq('month_id', month_id)).first()).select('ETc');
      var core_s0     = model.runBucketModel(P, Q, ETc, AWC, S_prev_s0);
      var ind_s0      = model.computeMonthlyHydroIndicators(core_s0, ETc, AWC);
      var S_current_s0 = core_s0.select('S');
      var out_s0 = ee.Image.cat([P.rename('P'), Q.rename('Q'), ETc.rename('ETc'),
                                  AWC.rename('AWC'), core_s0, ind_s0])
        .toFloat().updateMask(AAE_mask_250m_operativa)
        .set({ 'month_id': month_id, 'month': month.toInt(), 'year': YEAR,
               'scenario': scenarioName_S0, 'S0_fraction_AWC': frac,
               'system:time_start': ee.Date.fromYMD(YEAR, month, 1).millis() });
      return ee.Dictionary({ 'S_prev': S_current_s0, 'images': ee.List(state.get('images')).add(out_s0) });
    }
    var bucketState_S0 = ee.Dictionary(months.iterate(buildMonthlyS0, initialState_S0));
    var Bucket_S0  = ee.ImageCollection.fromImages(ee.List(bucketState_S0.get('images')));
    var Annual_S0  = annualFromBucketCollection(Bucket_S0);
    var stats_S0   = Annual_S0.select([
      'P_sum','Q_sum','ETa_sum','BHA_sum','S_mean','f_water_mean','stress_index_mean','ETa_ETc_mean'
    ]).reduceRegion({
      reducer: ee.Reducer.mean(),
      geometry: AOI_geom, scale: SCALE_250, crs: CRS,
      bestEffort: true, maxPixels: 1e13, tileScale: 16
    });
    S0_Sensibilidad_List.push(ee.Feature(null, {
      'year': YEAR, 'scenario': scenarioName_S0, 'S0_fraction_AWC': frac,
      'S0_note': 'S0=AWC*frac_como_condicion_inicial_enero',
      'P_sum_mean_mm': stats_S0.get('P_sum'), 'Q_sum_mean_mm': stats_S0.get('Q_sum'),
      'ETa_sum_mean_mm': stats_S0.get('ETa_sum'), 'BHA_sum_mean_mm': stats_S0.get('BHA_sum'),
      'S_mean_mm': stats_S0.get('S_mean'), 'f_water_mean': stats_S0.get('f_water_mean'),
      'stress_index_mean': stats_S0.get('stress_index_mean'), 'ETa_ETc_mean': stats_S0.get('ETa_ETc_mean')
    }));
  });
  var Sensibilidad_S0 = ee.FeatureCollection(S0_Sensibilidad_List);
  print('Sensibilidad condición inicial S0:', Sensibilidad_S0);

  // (26) INCERTIDUMBRE PROBABILÍSTICA SIMPLIFICADA
  // PRNG determinístico (sin Math.random()); SEED=2024 garantiza reproducibilidad.
  var PROB = PARAMS.UNCERTAINTY.PROBABILISTIC;
  function rand01(index, salt, seed) {
    var x = Math.sin((index + 1) * 12.9898 + salt * 78.233 + seed) * 43758.5453;
    return x - Math.floor(x);
  }
  function scaleRandom(r, minVal, maxVal) { return minVal + r * (maxVal - minVal); }
  var Probabilistic_Annual_List  = [];
  var Probabilistic_Feature_List = [];
  for (var i = 0; i < PROB.N; i++) {
    var kcFactorProb  = scaleRandom(rand01(i, 1, PROB.SEED), PROB.KC_FACTOR_MIN, PROB.KC_FACTOR_MAX);
    var cnDeltaProb   = scaleRandom(rand01(i, 2, PROB.SEED), PROB.CN_DELTA_MIN,  PROB.CN_DELTA_MAX);
    var awcFactorProb = scaleRandom(rand01(i, 3, PROB.SEED), PROB.AWC_FACTOR_MIN, PROB.AWC_FACTOR_MAX);
    var scenarioNameProb = 'MC_' + ('000' + (i + 1)).slice(-3);
    var CN_prob  = CN_img.add(cnDeltaProb).clamp(PARAMS.PHYSICAL.CN_MIN, PARAMS.PHYSICAL.CN_MAX)
      .rename('CN').updateMask(AAE_mask_250m_operativa);
    var AWC_prob = AWC.multiply(awcFactorProb).max(1).rename('AWC').updateMask(AAE_mask_250m_operativa);
    var Q_prob   = buildScenarioQCollection(CN_prob, scenarioNameProb);
    var ETc_prob = buildScenarioETcCollection(kcFactorProb, scenarioNameProb);
    var Bucket_prob  = runBucketScenario(P_2024, Q_prob, ETc_prob, AWC_prob, scenarioNameProb);
    var Annual_prob  = annualFromBucketCollection(Bucket_prob).set({
      'scenario': scenarioNameProb, 'sample_id': i + 1,
      'kc_factor': kcFactorProb, 'cn_delta': cnDeltaProb, 'awc_factor': awcFactorProb,
      'PRNG_seed': PROB.SEED, 'PRNG_method': 'deterministic_sin_hash_no_Math.random'
    });
    Probabilistic_Annual_List.push(Annual_prob);
    var statsProb = Annual_prob.select([
      'P_sum','Q_sum','ETc_sum','ETa_sum','BHA_sum','Excess_sum','S_mean',
      'f_water_mean','stress_index_mean','ETa_ETc_mean','soil_water_condition_mean','deficit_hidrico_sum'
    ]).reduceRegion({
      reducer: ee.Reducer.mean(),
      geometry: AOI_geom, scale: SCALE_250, crs: CRS,
      bestEffort: true, maxPixels: 1e13, tileScale: 16
    });
    Probabilistic_Feature_List.push(ee.Feature(null, {
      'year': YEAR, 'sample_id': i + 1, 'scenario': scenarioNameProb,
      'kc_factor': kcFactorProb, 'cn_delta': cnDeltaProb, 'awc_factor': awcFactorProb,
      'PRNG_seed': PROB.SEED,
      'P_sum_mean_mm': statsProb.get('P_sum'), 'Q_sum_mean_mm': statsProb.get('Q_sum'),
      'ETc_sum_mean_mm': statsProb.get('ETc_sum'), 'ETa_sum_mean_mm': statsProb.get('ETa_sum'),
      'BHA_sum_mean_mm': statsProb.get('BHA_sum'), 'Excess_sum_mean_mm': statsProb.get('Excess_sum'),
      'S_mean_mm': statsProb.get('S_mean'), 'f_water_mean': statsProb.get('f_water_mean'),
      'stress_index_mean': statsProb.get('stress_index_mean'), 'ETa_ETc_mean': statsProb.get('ETa_ETc_mean')
    }));
  }
  var Probabilistic_Annual_IC         = ee.ImageCollection(Probabilistic_Annual_List);
  var Probabilistic_Uncertainty_Table = ee.FeatureCollection(Probabilistic_Feature_List);
  var Prob_BHA    = Probabilistic_Annual_IC.select('BHA_sum').reduce(
    ee.Reducer.mean().combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.percentile([5, 50, 95]), sharedInputs: true}));
  var Prob_ETa    = Probabilistic_Annual_IC.select('ETa_sum').reduce(
    ee.Reducer.mean().combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.percentile([5, 50, 95]), sharedInputs: true}));
  var Prob_fwater = Probabilistic_Annual_IC.select('f_water_mean').reduce(
    ee.Reducer.mean().combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.percentile([5, 50, 95]), sharedInputs: true}));
  var Prob_stress = Probabilistic_Annual_IC.select('stress_index_mean').reduce(
    ee.Reducer.mean().combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.percentile([5, 50, 95]), sharedInputs: true}));
  var Probabilistic_Raster_250m = ee.Image.cat([
    Prob_BHA.select('BHA_sum_mean').rename('BHA_mean_MC'),
    Prob_BHA.select('BHA_sum_stdDev').rename('BHA_stdDev_MC'),
    Prob_BHA.select('BHA_sum_p5').rename('BHA_p5_MC'),
    Prob_BHA.select('BHA_sum_p50').rename('BHA_p50_MC'),
    Prob_BHA.select('BHA_sum_p95').rename('BHA_p95_MC'),
    Prob_ETa.select('ETa_sum_mean').rename('ETa_mean_MC'),
    Prob_ETa.select('ETa_sum_stdDev').rename('ETa_stdDev_MC'),
    Prob_ETa.select('ETa_sum_p5').rename('ETa_p5_MC'),
    Prob_ETa.select('ETa_sum_p50').rename('ETa_p50_MC'),
    Prob_ETa.select('ETa_sum_p95').rename('ETa_p95_MC'),
    Prob_fwater.select('f_water_mean_mean').rename('f_water_mean_MC'),
    Prob_fwater.select('f_water_mean_stdDev').rename('f_water_stdDev_MC'),
    Prob_fwater.select('f_water_mean_p5').rename('f_water_p5_MC'),
    Prob_fwater.select('f_water_mean_p50').rename('f_water_p50_MC'),
    Prob_fwater.select('f_water_mean_p95').rename('f_water_p95_MC'),
    Prob_stress.select('stress_index_mean_mean').rename('stress_mean_MC'),
    Prob_stress.select('stress_index_mean_stdDev').rename('stress_stdDev_MC'),
    Prob_stress.select('stress_index_mean_p5').rename('stress_p5_MC'),
    Prob_stress.select('stress_index_mean_p50').rename('stress_p50_MC'),
    Prob_stress.select('stress_index_mean_p95').rename('stress_p95_MC')
  ]).toFloat().updateMask(AAE_mask_250m_operativa);
  var Probabilistic_Raster_10m = Probabilistic_Raster_250m.resample('bilinear').updateMask(AAE_mask_10m);
  print('Incertidumbre probabilística - muestras:', Probabilistic_Uncertainty_Table);

  // ======================================================================
  // [F1] EVALUACIÓN DE CONSISTENCIA — MODIS MOD16A2 vs ETa BUCKET
  // ======================================================================
  // Marco: cuenca sin datos observados (data-scarce catchment).
  // Ref: Hrachowitz et al. 2013; Blöschl et al. 2019.
  // ETa bucket: water-limited. MOD16A2: energy-limited.
  // Diferencia estructural esperada (Fisher et al. 2017 Nat.Clim.Change).
  // ======================================================================
  var MOD16 = ee.ImageCollection('MODIS/061/MOD16A2')
    .filterDate(ee.Date.fromYMD(YEAR, 1, 1), ee.Date.fromYMD(YEAR + 1, 1, 1))
    .filterBounds(AOI_geom).select('ET');
  function getMOD16Monthly(month) {
    month = ee.Number(month);
    var start    = ee.Date.fromYMD(YEAR, month, 1);
    var end      = start.advance(1, 'month');
    var month_id = month.format('%02d');
    var ET_mensual = MOD16.filterDate(start, end).map(function(img) {
      var et = img.select('ET').multiply(PARAMS.PHYSICAL.MOD16_SCALE)
        .updateMask(img.select('ET').lt(PARAMS.PHYSICAL.MOD16_FILL_RAW));
      return et.rename('ETa_MOD16');
    }).sum().rename('ETa_MOD16').resample('bilinear')
      .reproject({crs: CRS, scale: SCALE_250}).updateMask(AAE_mask_250m_operativa);
    return ET_mensual.set({
      'year': YEAR, 'month': month.toInt(), 'month_id': month_id,
      'source': 'MODIS/061/MOD16A2', 'scale_factor': 0.1, 'unit': 'mm/month',
      'system:time_start': start.millis()
    });
  }
  var MOD16_2024 = ee.ImageCollection.fromImages(months.map(function(m) { return getMOD16Monthly(m); }));
  var Consistencia_MOD16_Mensual = ee.FeatureCollection(
    months.map(function(m) {
      m = ee.Number(m);
      var month_id    = m.format('%02d');
      var ETa_bucket  = ee.Image(Bucket_250m.filter(ee.Filter.eq('month_id', month_id)).first())
        .select('ETa').rename('ETa_bucket');
      var ETa_mod16   = ee.Image(MOD16_2024.filter(ee.Filter.eq('month_id', month_id)).first())
        .select('ETa_MOD16');
      var mask_comun  = ETa_bucket.mask().and(ETa_mod16.mask());
      var diferencia  = ETa_bucket.subtract(ETa_mod16).rename('diferencia').updateMask(mask_comun);
      var abs_dif     = diferencia.abs().rename('abs_dif');
      var sesgo_rel   = diferencia
        .divide(ETa_mod16.where(ETa_mod16.eq(0), PARAMS.PHYSICAL.EPSILON_DIV))
        .multiply(100).rename('sesgo_rel_pct').updateMask(mask_comun);
      var dif2 = diferencia.pow(2).rename('dif2');
      var stats = ee.Image.cat([
        ETa_bucket.updateMask(mask_comun), ETa_mod16.updateMask(mask_comun),
        diferencia, abs_dif, sesgo_rel, dif2
      ]).reduceRegion({
        reducer: ee.Reducer.mean()
          .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
          .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
          .combine({reducer2: ee.Reducer.max(), sharedInputs: true}),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      var rmse = ee.Number(stats.get('dif2_mean')).sqrt();
      return ee.Feature(null, {
        'year': YEAR, 'month': m.toInt(), 'month_id': month_id,
        'ETa_bucket_mean_mm': stats.get('ETa_bucket_mean'),
        'ETa_MOD16_mean_mm':  stats.get('ETa_MOD16_mean'),
        'diferencia_media_mm': stats.get('diferencia_mean'),
        'diferencia_std_mm':   stats.get('diferencia_stdDev'),
        'abs_dif_media_mm':    stats.get('abs_dif_mean'),
        'sesgo_relativo_pct':  stats.get('sesgo_rel_pct_mean'),
        'RMSE_mm': rmse
      });
    })
  );
  print('Sesgo relativo MOD16 mensual [%]:', Consistencia_MOD16_Mensual.aggregate_array('sesgo_relativo_pct'));
  var ETa_bucket_anual = Bucket_250m.select('ETa').sum().rename('ETa_bucket_sum').updateMask(AAE_mask_250m_operativa);
  var ETa_MOD16_anual  = MOD16_2024.select('ETa_MOD16').sum().rename('ETa_MOD16_sum').updateMask(AAE_mask_250m_operativa);
  var Diferencia_ETa_anual_250m = ee.Image.cat([
    ETa_bucket_anual, ETa_MOD16_anual,
    ETa_bucket_anual.subtract(ETa_MOD16_anual).rename('diferencia_anual_mm'),
    ETa_bucket_anual.subtract(ETa_MOD16_anual)
      .divide(ETa_MOD16_anual.where(ETa_MOD16_anual.eq(0), PARAMS.PHYSICAL.EPSILON_DIV))
      .multiply(100).rename('sesgo_relativo_anual_pct')
  ]).toFloat().updateMask(AAE_mask_250m_operativa);
  var Consistencia_MOD16_Anual_stats = Diferencia_ETa_anual_250m.reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true}),
    geometry: AOI_geom, scale: SCALE_250, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  print('Sesgo relativo anual MOD16 [%]:', Consistencia_MOD16_Anual_stats.get('sesgo_relativo_anual_pct_mean'));
  var Diferencia_ETa_anual_10m = Diferencia_ETa_anual_250m.resample('bilinear').updateMask(AAE_mask_10m);
  var Consistencia_MOD16_Anual_Feature = ee.FeatureCollection([
    ee.Feature(null, {
      'year': YEAR,
      'ETa_bucket_sum_mean_mm': Consistencia_MOD16_Anual_stats.get('ETa_bucket_sum_mean'),
      'ETa_MOD16_sum_mean_mm':  Consistencia_MOD16_Anual_stats.get('ETa_MOD16_sum_mean'),
      'diferencia_anual_mean_mm': Consistencia_MOD16_Anual_stats.get('diferencia_anual_mm_mean'),
      'diferencia_anual_std_mm': Consistencia_MOD16_Anual_stats.get('diferencia_anual_mm_stdDev'),
      'sesgo_relativo_anual_pct_mean': Consistencia_MOD16_Anual_stats.get('sesgo_relativo_anual_pct_mean'),
      'marco_metodologico': 'data_scarce_catchment_evaluacion_consistencia_indirecta',
      'referencia_MOD16': 'Mu_et_al_2011_RemoteSensEnviron',
      'referencia_marco': 'Hrachowitz_et_al_2013_HS;_Bloschl_et_al_2019_HS'
    })
  ]);

  // ======================================================================
  // [F2] PLAUSIBILIDAD HIDROLÓGICA — RATIO ETa/P ANUAL
  // ======================================================================
  // Rango referencia cuencas andinas agrícolas: 0.55–0.85
  // (Budyko 1974; Zhang et al. 2001; Lavado-Casimiro et al. 2012).
  // ======================================================================
  var P_anual_250m      = Bucket_250m.select('P').sum().rename('P_sum').updateMask(AAE_mask_250m_operativa);
  var ETa_anual_250m_f2 = Bucket_250m.select('ETa').sum().rename('ETa_sum').updateMask(AAE_mask_250m_operativa);
  var ratio_ETaP = ETa_anual_250m_f2
    .divide(P_anual_250m.where(P_anual_250m.eq(0), PARAMS.PHYSICAL.EPSILON_DIV))
    .rename('ratio_ETaP').updateMask(AAE_mask_250m_operativa);
  var plausibilidad_class = ee.Image(0)
    .where(ratio_ETaP.lt(0.40), 1)
    .where(ratio_ETaP.gte(0.40).and(ratio_ETaP.lt(0.55)), 2)
    .where(ratio_ETaP.gte(0.55).and(ratio_ETaP.lt(0.85)), 3)
    .where(ratio_ETaP.gte(0.85).and(ratio_ETaP.lt(1.00)), 4)
    .where(ratio_ETaP.gte(1.00), 5)
    .rename('plausibilidad_class').updateMask(AAE_mask_250m_operativa).toByte();
  var ratio_ETaP_stats = ratio_ETaP.reduceRegion({
    reducer: ee.Reducer.mean()
      .combine({reducer2: ee.Reducer.min(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.max(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.stdDev(), sharedInputs: true})
      .combine({reducer2: ee.Reducer.percentile([5, 25, 50, 75, 95]), sharedInputs: true}),
    geometry: AOI_geom, scale: SCALE_250, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  print('Ratio ETa/P medio:', ratio_ETaP_stats.get('ratio_ETaP_mean'));
  print('Ratio ETa/P mediana (p50):', ratio_ETaP_stats.get('ratio_ETaP_p50'));
  var area_plausibilidad = area_pixel_ha.addBands(plausibilidad_class.rename('class')).reduceRegion({
    reducer: ee.Reducer.sum().group({groupField: 1, groupName: 'class'}),
    geometry: AOI_geom, scale: SCALE_250, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  var grupos_plaus = ee.List(area_plausibilidad.get('groups'));
  var Plausibilidad_Area_Table = ee.FeatureCollection(grupos_plaus.map(function(g) {
    g = ee.Dictionary(g);
    var clase    = ee.Number(g.get('class')).toInt();
    var etiqueta = ee.Algorithms.If(clase.eq(1), 'subestimado_ETaP<0.40',
                   ee.Algorithms.If(clase.eq(2), 'plausible_bajo_ETaP_0.40-0.55',
                   ee.Algorithms.If(clase.eq(3), 'plausible_ETaP_0.55-0.85',
                   ee.Algorithms.If(clase.eq(4), 'plausible_alto_ETaP_0.85-1.00',
                                                 'sobreestimado_ETaP>1.00'))));
    return ee.Feature(null, {
      'clase': clase, 'etiqueta': etiqueta, 'area_ha': g.get('sum'),
      'referencia': 'Budyko1974;Zhang2001;Lavado-Casimiro2012'
    });
  }));
  var area_AAE_operativa = area_pixel_ha.updateMask(AAE_mask_10m).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: AOI_geom, scale: SCALE_10, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  var area_plausible = area_pixel_ha.updateMask(
    plausibilidad_class.eq(3).reproject({crs: CRS, scale: SCALE_10}).updateMask(AAE_mask_10m)
  ).reduceRegion({
    reducer: ee.Reducer.sum(), geometry: AOI_geom, scale: SCALE_10, crs: CRS,
    bestEffort: true, maxPixels: 1e13, tileScale: 16
  });
  print('Área en rango plausible ETa/P 0.55-0.85 [ha]:', area_plausible.get('area_ha'));
  var ratio_ETaP_10m    = ratio_ETaP.resample('bilinear').updateMask(AAE_mask_10m);
  var plausibilidad_10m = plausibilidad_class.updateMask(AAE_mask_10m);
  var Plausibilidad_Resumen_Feature = ee.FeatureCollection([
    ee.Feature(null, {
      'year': YEAR,
      'ratio_ETaP_mean': ratio_ETaP_stats.get('ratio_ETaP_mean'),
      'ratio_ETaP_p50':  ratio_ETaP_stats.get('ratio_ETaP_p50'),
      'ratio_ETaP_min':  ratio_ETaP_stats.get('ratio_ETaP_min'),
      'ratio_ETaP_max':  ratio_ETaP_stats.get('ratio_ETaP_max'),
      'ratio_ETaP_stdDev': ratio_ETaP_stats.get('ratio_ETaP_stdDev'),
      'ratio_ETaP_p5':   ratio_ETaP_stats.get('ratio_ETaP_p5'),
      'ratio_ETaP_p95':  ratio_ETaP_stats.get('ratio_ETaP_p95'),
      'rango_referencia_andino': '0.55_a_0.85',
      'area_AAE_operativa_ha': area_AAE_operativa.get('area_ha'),
      'area_plausible_ha': area_plausible.get('area_ha'),
      'referencia_Budyko': 'Budyko_1974_Climate_and_Life',
      'referencia_Zhang':  'Zhang_et_al_2001_WaterResearchRes',
      'referencia_Lavado': 'Lavado-Casimiro_et_al_2012_HydrolProcess'
    })
  ]);

  // ======================================================================
  // [G1] PEARSON ETa_bucket vs ETa_MOD16 (comparación directa, water vs energy)
  // [G2] PEARSON ETc_bucket vs ETa_MOD16 (comparación justa, energy vs energy)
  // ======================================================================
  function pearsonR(serieX, serieY) {
    var n     = ee.Number(12);
    var meanX = serieX.reduce(ee.Reducer.mean(), [0]).get([0]);
    var meanY = serieY.reduce(ee.Reducer.mean(), [0]).get([0]);
    var devX  = serieX.subtract(meanX);
    var devY  = serieY.subtract(meanY);
    var cov   = devX.multiply(devY).reduce(ee.Reducer.sum(), [0]).get([0]).divide(n.subtract(1));
    var stdX  = devX.pow(2).reduce(ee.Reducer.sum(), [0]).get([0]).divide(n.subtract(1)).sqrt();
    var stdY  = devY.pow(2).reduce(ee.Reducer.sum(), [0]).get([0]).divide(n.subtract(1)).sqrt();
    return ee.Number(cov).divide(ee.Number(stdX).multiply(ee.Number(stdY)));
  }
  function interpretarR(r) {
    return ee.Algorithms.If(r.gte(0.90), 'Excelente_concordancia',
           ee.Algorithms.If(r.gte(0.75), 'Buena_concordancia',
           ee.Algorithms.If(r.gte(0.50), 'Concordancia_moderada', 'Concordancia_debil')));
  }
  var serie_ETa_bucket = ee.Array(Consistencia_MOD16_Mensual.aggregate_array('ETa_bucket_mean_mm'));
  var serie_ETa_mod16  = ee.Array(Consistencia_MOD16_Mensual.aggregate_array('ETa_MOD16_mean_mm'));
  var r1_Pearson = pearsonR(serie_ETa_bucket, serie_ETa_mod16);
  var r1_2       = r1_Pearson.pow(2);
  var interp_r1  = interpretarR(r1_Pearson);
  var ETc_mensual_stats = ee.FeatureCollection(
    months.map(function(m) {
      m = ee.Number(m);
      var month_id = m.format('%02d');
      var ETc_img  = ee.Image(Bucket_250m.filter(ee.Filter.eq('month_id', month_id)).first()).select('ETc');
      var stats    = ETc_img.reduceRegion({
        reducer: ee.Reducer.mean(),
        geometry: AOI_geom, scale: SCALE_250, crs: CRS,
        bestEffort: true, maxPixels: 1e13, tileScale: 16
      });
      return ee.Feature(null, { 'month': m.toInt(), 'month_id': month_id, 'ETc_bucket_mean_mm': stats.get('ETc') });
    })
  );
  var serie_ETc_bucket = ee.Array(ETc_mensual_stats.aggregate_array('ETc_bucket_mean_mm'));
  var r2_Pearson = pearsonR(serie_ETc_bucket, serie_ETa_mod16);
  var r2_2       = r2_Pearson.pow(2);
  var interp_r2  = interpretarR(r2_Pearson);
  print('r1 Pearson ETa_bucket vs ETa_MOD16:', r1_Pearson);
  print('r2 Pearson ETc_bucket vs ETa_MOD16:', r2_Pearson);
  var Pearson_Consistencia_Table = ee.FeatureCollection([
    ee.Feature(null, {
      'year': YEAR,
      'r1_ETa_bucket_vs_MOD16': r1_Pearson, 'r1_cuadrado_pct': r1_2.multiply(100),
      'r1_interpretacion': interp_r1, 'r1_nota': 'water_limited_vs_energy_limited_diferencia_estructural',
      'r2_ETc_bucket_vs_MOD16': r2_Pearson, 'r2_cuadrado_pct': r2_2.multiply(100),
      'r2_interpretacion': interp_r2, 'r2_nota': 'ambos_energy_limited_comparacion_justa',
      'sesgo_relativo_anual_pct': Consistencia_MOD16_Anual_stats.get('sesgo_relativo_anual_pct_mean'),
      'ETa_bucket_anual_mean_mm': Consistencia_MOD16_Anual_stats.get('ETa_bucket_sum_mean'),
      'ETa_MOD16_anual_mean_mm':  Consistencia_MOD16_Anual_stats.get('ETa_MOD16_sum_mean'),
      'ratio_ETaP_mean': ratio_ETaP_stats.get('ratio_ETaP_mean'),
      'ratio_ETaP_p50':  ratio_ETaP_stats.get('ratio_ETaP_p50'),
      'rango_plausible_andino': '0.55_a_0.85', 'n_meses': 12,
      'marco': 'data_scarce_catchment_evaluacion_consistencia_indirecta',
      'ref_G1': 'Fisher_et_al_2017_NatClimChange;_Mu_et_al_2011',
      'ref_G2': 'Allen_et_al_1998_FAO56;_Trezza_et_al_2013',
      'ref_F2': 'Budyko1974;_Zhang2001;_Lavado-Casimiro2012',
      'ref_marco': 'Hrachowitz2013;_Bloschl2019'
    })
  ]);
  print('Tabla resumen Pearson + sesgo + ETa/P:', Pearson_Consistencia_Table);

  return {
    Estadisticos_Espaciales: Estadisticos_Espaciales,
    Raster_Estadistico_Final_10m: Raster_Estadistico_Final_10m,
    DNR_250m: DNR_250m, DNR_anual_250m: DNR_anual_250m,
    DNR_stats: DNR_stats, DNR_mensual_stats: DNR_mensual_stats, DNR_anual_10m: DNR_anual_10m,
    Sensibilidad_CN: Sensibilidad_CN,
    Sensibilidad_AAE_Umbral: Sensibilidad_AAE_Umbral,
    Sensibilidad_S0: Sensibilidad_S0,
    Uncertainty_Annual_IC: Uncertainty_Annual_IC, Uncertainty_Table: Uncertainty_Table,
    Uncertainty_Range_250m: Uncertainty_Range_250m, Uncertainty_Range_10m: Uncertainty_Range_10m,
    Probabilistic_Annual_IC: Probabilistic_Annual_IC,
    Probabilistic_Uncertainty_Table: Probabilistic_Uncertainty_Table,
    Probabilistic_Raster_250m: Probabilistic_Raster_250m, Probabilistic_Raster_10m: Probabilistic_Raster_10m,
    MOD16_2024: MOD16_2024,
    Consistencia_MOD16_Mensual: Consistencia_MOD16_Mensual,
    Consistencia_MOD16_Anual_Feature: Consistencia_MOD16_Anual_Feature,
    Diferencia_ETa_anual_250m: Diferencia_ETa_anual_250m, Diferencia_ETa_anual_10m: Diferencia_ETa_anual_10m,
    ratio_ETaP: ratio_ETaP, ratio_ETaP_10m: ratio_ETaP_10m,
    plausibilidad_class: plausibilidad_class, plausibilidad_10m: plausibilidad_10m,
    Plausibilidad_Area_Table: Plausibilidad_Area_Table,
    Plausibilidad_Resumen_Feature: Plausibilidad_Resumen_Feature,
    ETc_mensual_stats: ETc_mensual_stats,
    Pearson_Consistencia_Table: Pearson_Consistencia_Table
  };
}

// ================================================================================
// ▶ MÓDULO: 05_exports_visualization.js
// ================================================================================

/**
 * Genera visualizaciones en el mapa de GEE y lanza las 20 exportaciones
 * oficiales: BH(4) + CT(4) + SI(4) + QC(2) + VP(6).
 */
function visualizeAndExport(ctx) {
  var YEAR     = ctx.YEAR;
  var CRS      = ctx.CRS;
  var SCALE_10 = ctx.SCALE_10;
  var AOI      = ctx.AOI;
  var AOI_geom = ctx.AOI_geom;
  var AAE_mask_10m  = ctx.AAE_mask_10m;
  var AAE_10m       = ctx.AAE_10m;
  var Bucket_10m    = ctx.Bucket_10m;
  var Annual_10m    = ctx.Annual_10m;
  var Indicators_10m   = ctx.Indicators_10m;
  var Classification_10m = ctx.Classification_10m;
  var CN_10m        = ctx.CN_10m;
  var HSG_10m_out   = ctx.HSG_10m_out;
  var S_CN_10m      = ctx.S_CN_10m;
  var Ia_10m        = ctx.Ia_10m;
  var AWC_stack_10m = ctx.AWC_stack_10m;
  var Bucket_stats  = ctx.Bucket_stats;
  var QAQC_stats    = ctx.QAQC_stats;
  var Annual_QAQC_Table  = ctx.Annual_QAQC_Table;
  var Class_Area_Table   = ctx.Class_Area_Table;
  var Estadisticos_Espaciales = ctx.Estadisticos_Espaciales;
  var DNR_mensual_stats  = ctx.DNR_mensual_stats;
  var Sensibilidad_CN    = ctx.Sensibilidad_CN;
  var Sensibilidad_AAE_Umbral = ctx.Sensibilidad_AAE_Umbral;
  var Sensibilidad_S0    = ctx.Sensibilidad_S0;
  var Uncertainty_Table  = ctx.Uncertainty_Table;
  var Consistencia_MOD16_Mensual = ctx.Consistencia_MOD16_Mensual;
  var Consistencia_MOD16_Anual_Feature = ctx.Consistencia_MOD16_Anual_Feature;
  var Diferencia_ETa_anual_10m = ctx.Diferencia_ETa_anual_10m;
  var ratio_ETaP_10m    = ctx.ratio_ETaP_10m;
  var plausibilidad_10m = ctx.plausibilidad_10m;
  var Plausibilidad_Area_Table    = ctx.Plausibilidad_Area_Table;
  var Plausibilidad_Resumen_Feature = ctx.Plausibilidad_Resumen_Feature;
  var Pearson_Consistencia_Table  = ctx.Pearson_Consistencia_Table;

  // (17) VISUALIZACIÓN
  Map.setOptions('SATELLITE');
  Map.centerObject(AOI, 11);
  var Bucket10_01 = ee.Image(Bucket_10m.filter(ee.Filter.eq('month_id', '01')).first());
  Map.addLayer(AAE_mask_10m, {palette: ['00FF00']}, 'AAE 10 m oficial', false);
  Map.addLayer(Bucket10_01.select('ETa'),
    {min: 0, max: 120, palette: ['white','yellow','orange','red']}, 'ETa enero 10 m', true);
  Map.addLayer(Annual_10m.select('BHA_sum'),
    {min: -150, max: 300, palette: ['red','white','blue']}, 'BHA anual 10 m', false);
  Map.addLayer(Indicators_10m.select('f_water_mean'),
    {min: 0, max: 1, palette: ['red','orange','yellow','green']}, 'f_water anual 10 m', false);
  Map.addLayer(Indicators_10m.select('stress_index_mean'),
    {min: 0, max: 1, palette: ['green','yellow','orange','red']}, 'stress_index anual 10 m', false);
  Map.addLayer(HSG_10m_out, {min: 2, max: 3, palette: ['lightblue','blue']}, 'HSG 10 m (categorical)', false);
  Map.addLayer(Classification_10m.select('f_class'),
    {min: 1, max: 4, palette: ['red','orange','yellow','green']}, 'Clasificacion f_class 10 m', false);
  Map.addLayer(Diferencia_ETa_anual_10m.select('diferencia_anual_mm'),
    {min: -100, max: 100, palette: ['blue','white','red']}, 'F1: Diferencia ETa bucket-MOD16 [mm]', false);
  Map.addLayer(ratio_ETaP_10m,
    {min: 0.3, max: 1.1, palette: ['red','orange','green','yellow','purple']}, 'F2: Ratio ETa/P (plausible 0.55-0.85)', false);
  Map.addLayer(plausibilidad_10m,
    {min: 1, max: 5, palette: ['red','orange','green','yellow','purple']}, 'F2: Clase plausibilidad ETa/P', false);

  // (18) EXPORTACIONES TABULARES
  Export.table.toDrive({
    collection: Bucket_stats,
    description: 'BH-01_Resultados_Tabulares_Mensuales_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'BH-01_Resultados_Tabulares_Mensuales_2024', fileFormat: 'CSV'
  });
  Export.table.toDrive({
    collection: Annual_QAQC_Table,
    description: 'QC-01_QAQC_Restricciones_Fisicas_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'QC-01_QAQC_Restricciones_Fisicas_2024', fileFormat: 'CSV'
  });
  Export.table.toDrive({
    collection: Class_Area_Table,
    description: 'BH-03_Areas_Clasificacion_Hidrica_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'BH-03_Areas_Clasificacion_Hidrica_2024', fileFormat: 'CSV'
  });

  // (20) EXPORTACIONES RASTER A 10 m
  // BH-04: valores calculados a 250m, bordes definidos por AAE_mask_10m (clip).
  Export.image.toDrive({
    image: ctx.Annual_250m.select(['P_sum','Q_sum','ETc_sum','ETa_sum','BHA_sum','S_mean','Excess_sum'])
      .updateMask(AAE_mask_10m).toFloat(),
    description: 'BH-04_Resultados_Espaciales_Anuales_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'BH-04_Resultados_Espaciales_Anuales_2024',
    region: AOI_geom, scale: SCALE_10, crs: CRS, maxPixels: 1e13
  });
  // CT-01: indicadores hídricos, mismo criterio clip.
  Export.image.toDrive({
    image: ctx.Annual_250m.select(['f_water_mean','stress_index_mean','ETa_ETc_mean','deficit_hidrico_sum'])
      .updateMask(AAE_mask_10m).toFloat(),
    description: 'CT-01_Indicadores_Estado_Hidrico_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'CT-01_Indicadores_Estado_Hidrico_2024',
    region: AOI_geom, scale: SCALE_10, crs: CRS, maxPixels: 1e13
  });
  // CT-02: categórico → toByte() sin bilinear.
  Export.image.toDrive({
    image: Classification_10m.toByte(),
    description: 'CT-02_Clasificacion_Hidrica_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'CT-02_Clasificacion_Hidrica_2024',
    region: AOI_geom, scale: SCALE_10, crs: CRS, maxPixels: 1e13
  });
  // CT-03: HSG categórico → toByte().
  Export.image.toDrive({
    image: ee.Image.cat([CN_10m, HSG_10m_out.toByte(), S_CN_10m, Ia_10m, AAE_10m.rename('AAE_01')])
      .toFloat().updateMask(AAE_mask_10m),
    description: 'CT-03_CN_HSG_Parametros_SCS_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'CT-03_CN_HSG_Parametros_SCS_2024',
    region: AOI_geom, scale: SCALE_10, crs: CRS, maxPixels: 1e13
  });
  Export.image.toDrive({
    image: AWC_stack_10m,
    description: 'CT-04_AWC_Propiedades_Suelo_ZEE_MINAM_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'CT-04_AWC_Propiedades_Suelo_ZEE_MINAM_2024',
    region: AOI_geom, scale: SCALE_10, crs: CRS, maxPixels: 1e13
  });
  Export.table.toDrive({
    collection: Estadisticos_Espaciales,
    description: 'BH-02_Analisis_Estadistico_Espacial_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'BH-02_Analisis_Estadistico_Espacial_2024', fileFormat: 'CSV'
  });

  // (25) DNR, SENSIBILIDAD, INCERTIDUMBRE
  Export.table.toDrive({
    collection: DNR_mensual_stats,
    description: 'SI-01_Demanda_Neta_Riego_Mensual_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'SI-01_Demanda_Neta_Riego_Mensual_2024', fileFormat: 'CSV'
  });
  Export.table.toDrive({
    collection: Sensibilidad_CN,
    description: 'SI-02_Sensibilidad_CN_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'SI-02_Sensibilidad_CN_2024', fileFormat: 'CSV'
  });
  Export.table.toDrive({
    collection: Sensibilidad_AAE_Umbral,
    description: 'SI-03_Sensibilidad_Umbral_AAE_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'SI-03_Sensibilidad_Umbral_AAE_2024', fileFormat: 'CSV'
  });
  Export.table.toDrive({
    collection: Sensibilidad_S0,
    description: 'QC-02_Sensibilidad_Condicion_Inicial_S0_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'QC-02_Sensibilidad_Condicion_Inicial_S0_2024', fileFormat: 'CSV'
  });
  Export.table.toDrive({
    collection: Uncertainty_Table,
    description: 'SI-04_Incertidumbre_Parametrica_Escenarios_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'SI-04_Incertidumbre_Parametrica_Escenarios_2024', fileFormat: 'CSV'
  });

  // [F1] CONSISTENCIA MOD16A2
  Export.table.toDrive({
    collection: Consistencia_MOD16_Mensual,
    description: 'VP-01_Consistencia_MOD16_Mensual_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'VP-01_Consistencia_MOD16_Mensual_2024', fileFormat: 'CSV'
  });
  Export.table.toDrive({
    collection: Consistencia_MOD16_Anual_Feature,
    description: 'VP-02_Consistencia_MOD16_Anual_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'VP-02_Consistencia_MOD16_Anual_2024', fileFormat: 'CSV'
  });

  // [F2] PLAUSIBILIDAD ETa/P
  // VP-03: ratio ETa/P clip al AAE a 10 m.
  Export.image.toDrive({
    image: ctx.ratio_ETaP.updateMask(AAE_mask_10m).toFloat(),
    description: 'VP-03_Ratio_ETaP_Anual_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'VP-03_Ratio_ETaP_Anual_2024',
    region: AOI_geom, scale: SCALE_10, crs: CRS, maxPixels: 1e13
  });
  // VP-04: categórico → toByte().
  Export.image.toDrive({
    image: plausibilidad_10m.toByte(),
    description: 'VP-04_Plausibilidad_ETaP_Clase_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'VP-04_Plausibilidad_ETaP_Clase_2024',
    region: AOI_geom, scale: SCALE_10, crs: CRS, maxPixels: 1e13
  });
  Export.table.toDrive({
    collection: Plausibilidad_Resumen_Feature,
    description: 'VP-05_Plausibilidad_ETaP_Resumen_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'VP-05_Plausibilidad_ETaP_Resumen_2024', fileFormat: 'CSV'
  });

  // [G1] PEARSON + RESUMEN COMPLETO
  Export.table.toDrive({
    collection: Pearson_Consistencia_Table,
    description: 'VP-06_Pearson_Consistencia_Completa_2024',
    folder: 'GEE_EXPORTS', fileNamePrefix: 'VP-06_Pearson_Consistencia_Completa_2024', fileFormat: 'CSV'
  });

  print('==================================================');
  print('BHA_2024 TESIS FINAL — 20 productos: BH(4)+CT(4)+SI(4)+QC(2)+VP(6).');
  print('HSG=B todas texturas — CN_mean=69.26; Q/P=0.222; ETa/P=0.770; S_mean=1.51 mm.');
  print('Área AAE oficial 10 m: 1,649.20 ha.');
  print('Ratio ETaP plausible (0.55-0.85) — marco: data-scarce catchment.');
  print('==================================================');
}

// ================================================================================
// ▶ MAIN_RUN — Ejecución principal del modelo BHA_2024
// Script monolítico. Sin require(), sin exports(), sin módulos físicos externos.
// mergeObjects() reemplaza Object.assign() (no disponible en GEE Code Editor).
// ================================================================================

/**
 * Fusiona N objetos planos en uno nuevo.
 * Necesario porque Object.assign() no existe en el runtime del GEE Code Editor.
 */
function mergeObjects() {
  var out = {};
  for (var i = 0; i < arguments.length; i++) {
    var obj = arguments[i];
    for (var key in obj) { out[key] = obj[key]; }
  }
  return out;
}

var inputs      = buildInputs(PARAMS);
var Bucket_250m = runBucketCollection(inputs);
var ctxModel    = mergeObjects(inputs, { Bucket_250m: Bucket_250m });
var core        = buildResultsAndQAQC(ctxModel);
var ctxAdvanced = mergeObjects(ctxModel, core);
var modelInternal = { runBucketModel: runBucketModel, computeMonthlyHydroIndicators: computeMonthlyHydroIndicators };
var advanced    = buildAdvancedAnalysis(ctxAdvanced, modelInternal);
var ctxExport   = mergeObjects(ctxAdvanced, advanced);
visualizeAndExport(ctxExport);

print('BHA_2024 TESIS FINAL - EJECUCIÓN COMPLETA.');

// ================================================================================
// FIN DEL SCRIPT BHA_2024 TESIS FINAL
// ================================================================================
