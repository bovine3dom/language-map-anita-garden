-- clickhouse-local
-- Build a local language-composition field, estimate its Jacobian, then aggregate to H3.
-- Each resolution-7 cell uses language counts from itself and adjacent resolution-7 cells.
-- The Jacobian fit uses a wider neighborhood of resolution-7 cell centers.
-- Its norm is in language-share units per km.

CREATE TEMPORARY TABLE point_data
ENGINE = MergeTree
ORDER BY (local_h3, language)
AS
SELECT
    language,
    toFloat64(ifNull(people, 0)) AS people,
    geoToH3(lon, lat, 6) AS local_h3,
    geoToH3(lon, lat, 6) AS output_h3
FROM
(
    SELECT
        toFloat64(ifNull(lon, 0)) AS lon,
        toFloat64(ifNull(lat, 0)) AS lat,
        assumeNotNull(language) AS language,
        people
    FROM file('data/dots.csv', CSVWithNames)
    WHERE isNotNull(lon) AND isNotNull(lat) AND isNotNull(language)
);

CREATE TEMPORARY TABLE cells
ENGINE = MergeTree
ORDER BY h3
AS
SELECT
    local_h3 AS h3,
    any(output_h3) AS output_h3,
    tupleElement(h3ToGeo(local_h3), 1) AS lat,
    tupleElement(h3ToGeo(local_h3), 2) AS lon
FROM point_data
GROUP BY local_h3;

CREATE TEMPORARY TABLE cell_languages
ENGINE = MergeTree
ORDER BY (h3, language)
AS
SELECT
    local_h3 AS h3,
    language,
    sum(people) AS people
FROM point_data
GROUP BY h3, language;

WITH
smoothing_candidates AS
(
    SELECT
        h3 AS target_h3,
        arrayJoin(h3kRing(h3, 1)) AS source_h3
    FROM cells
),
local_language_counts AS
(
    SELECT
        smoothing_candidates.target_h3,
        cell_languages.language,
        sum(cell_languages.people) AS language_people
    FROM smoothing_candidates
    INNER JOIN cell_languages
        ON cell_languages.h3 = smoothing_candidates.source_h3
    GROUP BY smoothing_candidates.target_h3, cell_languages.language
),
local_totals AS
(
    SELECT
        target_h3,
        sum(language_people) AS total_people
    FROM local_language_counts
    GROUP BY target_h3
),
local_proportions AS
(
    SELECT
        local_language_counts.target_h3 AS h3,
        local_language_counts.language,
        local_language_counts.language_people / local_totals.total_people AS proportion
    FROM local_language_counts
    INNER JOIN local_totals USING (target_h3)
),
derivative_candidates AS
(
    SELECT
        h3 AS center_h3,
        arrayJoin(h3kRing(h3, 2)) AS sample_h3
    FROM cells
),
cell_pairs AS
(
    SELECT
        derivative_candidates.center_h3,
        derivative_candidates.sample_h3,
        6371.0088 * radians(
            if(
                sample.lon - center.lon > 180,
                sample.lon - center.lon - 360,
                if(sample.lon - center.lon < -180, sample.lon - center.lon + 360, sample.lon - center.lon)
            )
        ) * cos(radians(center.lat)) AS dx_km,
        6371.0088 * radians(sample.lat - center.lat) AS dy_km
    FROM derivative_candidates
    INNER JOIN cells AS center
        ON center.h3 = derivative_candidates.center_h3
    INNER JOIN cells AS sample
        ON sample.h3 = derivative_candidates.sample_h3
),
centered_stats AS
(
    SELECT
        center_h3,
        count() AS n,
        sum(dx_km) AS sx,
        sum(dy_km) AS sy,
        sum(dx_km * dx_km) - sum(dx_km) * sum(dx_km) / count() AS sxx,
        sum(dx_km * dy_km) - sum(dx_km) * sum(dy_km) / count() AS sxy,
        sum(dy_km * dy_km) - sum(dy_km) * sum(dy_km) / count() AS syy
    FROM cell_pairs
    GROUP BY center_h3
),
language_stats AS
(
    SELECT
        cell_pairs.center_h3,
        local_proportions.language,
        sum(local_proportions.proportion) AS sv,
        sum(cell_pairs.dx_km * local_proportions.proportion) AS sxv_raw,
        sum(cell_pairs.dy_km * local_proportions.proportion) AS syv_raw
    FROM cell_pairs
    INNER JOIN local_proportions
        ON local_proportions.h3 = cell_pairs.sample_h3
    GROUP BY cell_pairs.center_h3, local_proportions.language
),
gradient_inputs AS
(
    SELECT
        centered_stats.center_h3,
        language_stats.language,
        centered_stats.n,
        centered_stats.sxx,
        centered_stats.sxy,
        centered_stats.syy,
        language_stats.sv,
        language_stats.sxv_raw - centered_stats.sx * language_stats.sv / centered_stats.n AS sxv,
        language_stats.syv_raw - centered_stats.sy * language_stats.sv / centered_stats.n AS syv,
        centered_stats.sxx * centered_stats.syy - centered_stats.sxy * centered_stats.sxy AS determinant
    FROM centered_stats
    INNER JOIN language_stats USING (center_h3)
),
gradients AS
(
    SELECT
        center_h3,
        language,
        if(
            n >= 6 AND determinant > 1e-4 * sxx * syy,
            (syy * sxv - sxy * syv) / nullIf(determinant, 0),
            CAST(NULL, 'Nullable(Float64)')
        ) AS gx,
        if(
            n >= 6 AND determinant > 1e-4 * sxx * syy,
            (sxx * syv - sxy * sxv) / nullIf(determinant, 0),
            CAST(NULL, 'Nullable(Float64)')
        ) AS gy
    FROM gradient_inputs
),
gram AS
(
    SELECT
        center_h3,
        sum(gx * gx) AS jxx,
        sum(gx * gy) AS jxy,
        sum(gy * gy) AS jyy
    FROM gradients
    WHERE isNotNull(gx) AND isNotNull(gy)
    GROUP BY center_h3
),
cell_norms AS
(
    SELECT
        cells.output_h3 AS h3,
        sqrt(
            greatest(
                0.0,
                (jxx + jyy + sqrt((jxx - jyy) * (jxx - jyy) + 4.0 * jxy * jxy)) / 2.0
            )
        ) AS spectral_norm
    FROM gram
    INNER JOIN cells
        ON cells.h3 = gram.center_h3
),
h3_norms AS
(
    SELECT
        h3,
        avg(spectral_norm) AS value
    FROM cell_norms
    GROUP BY h3
),
h3_languages AS
(
    SELECT
        output_h3 AS h3,
        arrayStringConcat(
            arraySort(groupUniqArray(replaceRegexpOne(language, '^.*\\.', ''))),
            ', '
        ) AS languages
    FROM point_data
    GROUP BY h3
)
SELECT
    toUInt32(bitAnd(h3, 4294967295)) AS index_lower,
    toUInt32(bitShiftRight(h3, 32)) AS index_upper,
    h3_norms.value AS value,
    h3_languages.languages AS languages
FROM h3_norms
LEFT JOIN h3_languages USING (h3)
INTO OUTFILE 'out-spectral.arrow'
TRUNCATE
FORMAT Arrow
SETTINGS output_format_arrow_compression_method = 'none';
