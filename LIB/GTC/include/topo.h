#pragma once

// Please use "dtopo" on shenchao C2 cluster to generate the topology table.

/*
 * Shenchao C2 cluster topology lookup.
 *
 * Hostname format: "cnXXXXX" where XXXXX is 00001..23552.
 * Each rack has exactly 128 consecutive nodes.
 *
 * Topology hierarchy (dtopo output):
 *   Level 3: cabinetRow  (A..G)        — 7 rows
 *   Level 2: cabinet     (A01..G12)    — 92 cabinets, each has 2 racks
 *   Level 1: rack        (A01-0..G12-1)— 184 racks, each has 128 nodes
 *
 * Usage:
 *   const char *host = mys_hostname();  // e.g. "cn00001"
 *   int node = shenchao_node_id(host);
 *   int rack = shenchao_rack_id(host);
 *   int cab  = shenchao_cabinet_id(host);
 *   int row  = shenchao_cabinet_row_id(host);
 *
 * Two nodes with the same rack_id share a rack switch (128 nodes).
 * Two nodes with the same cabinet_id are in the same cabinet (256 nodes, 2 racks).
 * Two nodes with the same cabinet_row_id are in the same row (up to 3584 nodes).
 */

#include <cstdlib>
#include <cstring>

/* ---- lookup table --------------------------------------------------------
 *
 * 184 racks, indexed 0..183, each entry stores {cabinet_row_id, cabinet_id}.
 * Derived from `dtopo` output: A01-0..A20-1 (28 racks), B01-0..B20-1 (28),
 * C01-0..C20-1 (28), D01-0..D20-1 (28), E01-0..E20-1 (28), F01-0..F20-1 (28),
 * G05-0..G12-1 (16).  Total = 6*28 + 16 = 184.
 *
 * Within each cabinetRow, cabinets are numbered sequentially (A01=0, A02=1, ...).
 * cabinet_id is globally unique across the cluster (0..91).
 */

struct shenchao_entry {
    int cabinet_row_id;   /* 0=A, 1=B, 2=C, 3=D, 4=E, 5=F, 6=G */
    int cabinet_id;       /* 0..91, globally unique */
    char rack_name[8];    /* e.g. "A01-0" */
    char cabinet_name[4]; /* e.g. "A01" */
};

/* 184 entries: rack 0 = A01-0 (cn00001-cn00128), rack 183 = G12-1 (cn23425-cn23552) */
static const shenchao_entry SHENCHAO_TABLE[184] = {
    /* row A: 14 cabinets (A01..A07, A14..A20), 28 racks, cabinet_id 0..13 */
    {0,  0, "A01-0", "A01"}, {0,  0, "A01-1", "A01"},
    {0,  1, "A02-0", "A02"}, {0,  1, "A02-1", "A02"},
    {0,  2, "A03-0", "A03"}, {0,  2, "A03-1", "A03"},
    {0,  3, "A04-0", "A04"}, {0,  3, "A04-1", "A04"},
    {0,  4, "A05-0", "A05"}, {0,  4, "A05-1", "A05"},
    {0,  5, "A06-0", "A06"}, {0,  5, "A06-1", "A06"},
    {0,  6, "A07-0", "A07"}, {0,  6, "A07-1", "A07"},
    {0,  7, "A14-0", "A14"}, {0,  7, "A14-1", "A14"},
    {0,  8, "A15-0", "A15"}, {0,  8, "A15-1", "A15"},
    {0,  9, "A16-0", "A16"}, {0,  9, "A16-1", "A16"},
    {0, 10, "A17-0", "A17"}, {0, 10, "A17-1", "A17"},
    {0, 11, "A18-0", "A18"}, {0, 11, "A18-1", "A18"},
    {0, 12, "A19-0", "A19"}, {0, 12, "A19-1", "A19"},
    {0, 13, "A20-0", "A20"}, {0, 13, "A20-1", "A20"},
    /* row B: 14 cabinets (B01..B07, B14..B20), 28 racks, cabinet_id 14..27 */
    {1, 14, "B01-0", "B01"}, {1, 14, "B01-1", "B01"},
    {1, 15, "B02-0", "B02"}, {1, 15, "B02-1", "B02"},
    {1, 16, "B03-0", "B03"}, {1, 16, "B03-1", "B03"},
    {1, 17, "B04-0", "B04"}, {1, 17, "B04-1", "B04"},
    {1, 18, "B05-0", "B05"}, {1, 18, "B05-1", "B05"},
    {1, 19, "B06-0", "B06"}, {1, 19, "B06-1", "B06"},
    {1, 20, "B07-0", "B07"}, {1, 20, "B07-1", "B07"},
    {1, 21, "B14-0", "B14"}, {1, 21, "B14-1", "B14"},
    {1, 22, "B15-0", "B15"}, {1, 22, "B15-1", "B15"},
    {1, 23, "B16-0", "B16"}, {1, 23, "B16-1", "B16"},
    {1, 24, "B17-0", "B17"}, {1, 24, "B17-1", "B17"},
    {1, 25, "B18-0", "B18"}, {1, 25, "B18-1", "B18"},
    {1, 26, "B19-0", "B19"}, {1, 26, "B19-1", "B19"},
    {1, 27, "B20-0", "B20"}, {1, 27, "B20-1", "B20"},
    /* row C: 14 cabinets (C01..C07, C14..C20), 28 racks, cabinet_id 28..41 */
    {2, 28, "C01-0", "C01"}, {2, 28, "C01-1", "C01"},
    {2, 29, "C02-0", "C02"}, {2, 29, "C02-1", "C02"},
    {2, 30, "C03-0", "C03"}, {2, 30, "C03-1", "C03"},
    {2, 31, "C04-0", "C04"}, {2, 31, "C04-1", "C04"},
    {2, 32, "C05-0", "C05"}, {2, 32, "C05-1", "C05"},
    {2, 33, "C06-0", "C06"}, {2, 33, "C06-1", "C06"},
    {2, 34, "C07-0", "C07"}, {2, 34, "C07-1", "C07"},
    {2, 35, "C14-0", "C14"}, {2, 35, "C14-1", "C14"},
    {2, 36, "C15-0", "C15"}, {2, 36, "C15-1", "C15"},
    {2, 37, "C16-0", "C16"}, {2, 37, "C16-1", "C16"},
    {2, 38, "C17-0", "C17"}, {2, 38, "C17-1", "C17"},
    {2, 39, "C18-0", "C18"}, {2, 39, "C18-1", "C18"},
    {2, 40, "C19-0", "C19"}, {2, 40, "C19-1", "C19"},
    {2, 41, "C20-0", "C20"}, {2, 41, "C20-1", "C20"},
    /* row D: 14 cabinets (D01..D07, D14..D20), 28 racks, cabinet_id 42..55 */
    {3, 42, "D01-0", "D01"}, {3, 42, "D01-1", "D01"},
    {3, 43, "D02-0", "D02"}, {3, 43, "D02-1", "D02"},
    {3, 44, "D03-0", "D03"}, {3, 44, "D03-1", "D03"},
    {3, 45, "D04-0", "D04"}, {3, 45, "D04-1", "D04"},
    {3, 46, "D05-0", "D05"}, {3, 46, "D05-1", "D05"},
    {3, 47, "D06-0", "D06"}, {3, 47, "D06-1", "D06"},
    {3, 48, "D07-0", "D07"}, {3, 48, "D07-1", "D07"},
    {3, 49, "D14-0", "D14"}, {3, 49, "D14-1", "D14"},
    {3, 50, "D15-0", "D15"}, {3, 50, "D15-1", "D15"},
    {3, 51, "D16-0", "D16"}, {3, 51, "D16-1", "D16"},
    {3, 52, "D17-0", "D17"}, {3, 52, "D17-1", "D17"},
    {3, 53, "D18-0", "D18"}, {3, 53, "D18-1", "D18"},
    {3, 54, "D19-0", "D19"}, {3, 54, "D19-1", "D19"},
    {3, 55, "D20-0", "D20"}, {3, 55, "D20-1", "D20"},
    /* row E: 14 cabinets (E01..E07, E14..E20), 28 racks, cabinet_id 56..69 */
    {4, 56, "E01-0", "E01"}, {4, 56, "E01-1", "E01"},
    {4, 57, "E02-0", "E02"}, {4, 57, "E02-1", "E02"},
    {4, 58, "E03-0", "E03"}, {4, 58, "E03-1", "E03"},
    {4, 59, "E04-0", "E04"}, {4, 59, "E04-1", "E04"},
    {4, 60, "E05-0", "E05"}, {4, 60, "E05-1", "E05"},
    {4, 61, "E06-0", "E06"}, {4, 61, "E06-1", "E06"},
    {4, 62, "E07-0", "E07"}, {4, 62, "E07-1", "E07"},
    {4, 63, "E14-0", "E14"}, {4, 63, "E14-1", "E14"},
    {4, 64, "E15-0", "E15"}, {4, 64, "E15-1", "E15"},
    {4, 65, "E16-0", "E16"}, {4, 65, "E16-1", "E16"},
    {4, 66, "E17-0", "E17"}, {4, 66, "E17-1", "E17"},
    {4, 67, "E18-0", "E18"}, {4, 67, "E18-1", "E18"},
    {4, 68, "E19-0", "E19"}, {4, 68, "E19-1", "E19"},
    {4, 69, "E20-0", "E20"}, {4, 69, "E20-1", "E20"},
    /* row F: 14 cabinets (F01..F07, F14..F20), 28 racks, cabinet_id 70..83 */
    {5, 70, "F01-0", "F01"}, {5, 70, "F01-1", "F01"},
    {5, 71, "F02-0", "F02"}, {5, 71, "F02-1", "F02"},
    {5, 72, "F03-0", "F03"}, {5, 72, "F03-1", "F03"},
    {5, 73, "F04-0", "F04"}, {5, 73, "F04-1", "F04"},
    {5, 74, "F05-0", "F05"}, {5, 74, "F05-1", "F05"},
    {5, 75, "F06-0", "F06"}, {5, 75, "F06-1", "F06"},
    {5, 76, "F07-0", "F07"}, {5, 76, "F07-1", "F07"},
    {5, 77, "F14-0", "F14"}, {5, 77, "F14-1", "F14"},
    {5, 78, "F15-0", "F15"}, {5, 78, "F15-1", "F15"},
    {5, 79, "F16-0", "F16"}, {5, 79, "F16-1", "F16"},
    {5, 80, "F17-0", "F17"}, {5, 80, "F17-1", "F17"},
    {5, 81, "F18-0", "F18"}, {5, 81, "F18-1", "F18"},
    {5, 82, "F19-0", "F19"}, {5, 82, "F19-1", "F19"},
    {5, 83, "F20-0", "F20"}, {5, 83, "F20-1", "F20"},
    /* row G: 8 cabinets (G05..G12), 16 racks, cabinet_id 84..91 */
    {6, 84, "G05-0", "G05"}, {6, 84, "G05-1", "G05"},
    {6, 85, "G06-0", "G06"}, {6, 85, "G06-1", "G06"},
    {6, 86, "G07-0", "G07"}, {6, 86, "G07-1", "G07"},
    {6, 87, "G08-0", "G08"}, {6, 87, "G08-1", "G08"},
    {6, 88, "G09-0", "G09"}, {6, 88, "G09-1", "G09"},
    {6, 89, "G10-0", "G10"}, {6, 89, "G10-1", "G10"},
    {6, 90, "G11-0", "G11"}, {6, 90, "G11-1", "G11"},
    {6, 91, "G12-0", "G12"}, {6, 91, "G12-1", "G12"},
};

static const char SHENCHAO_ROW_NAMES[7][2] = {"A", "B", "C", "D", "E", "F", "G"};

#define SHENCHAO_NODES_PER_RACK 128
#define SHENCHAO_NUM_RACKS      184
#define SHENCHAO_NUM_CABINETS   92
#define SHENCHAO_NUM_ROWS       7

/* node_id: 1..23552 (matches hostname cnXXXXX numbering). Returns -1 on failure. */
static inline int shenchao_node_id(const char *hostname)
{
    if (!hostname || hostname[0] != 'c' || hostname[1] != 'n') return -1;
    int n = atoi(hostname + 2);
    return (n >= 1 && n <= SHENCHAO_NUM_RACKS * SHENCHAO_NODES_PER_RACK) ? n : -1;
}

/* rack_id: 0..183.  Same value = same rack (128 nodes share one rack switch). Returns -1 on failure. */
static inline int shenchao_rack_id(const char *hostname)
{
    int id = shenchao_node_id(hostname);
    return id > 0 ? (id - 1) / SHENCHAO_NODES_PER_RACK : -1;
}

/* rack_name: e.g. "A01-0". Returns NULL on failure. */
static inline const char *shenchao_rack_name(const char *hostname)
{
    int rack = shenchao_rack_id(hostname);
    return rack >= 0 ? SHENCHAO_TABLE[rack].rack_name : NULL;
}

/* cabinet_id: 0..91.  Same value = same cabinet (256 nodes, 2 racks). Returns -1 on failure. */
static inline int shenchao_cabinet_id(const char *hostname)
{
    int rack = shenchao_rack_id(hostname);
    return rack >= 0 ? SHENCHAO_TABLE[rack].cabinet_id : -1;
}

/* cabinet_name: e.g. "A01". Returns NULL on failure. */
static inline const char *shenchao_cabinet_name(const char *hostname)
{
    int rack = shenchao_rack_id(hostname);
    return rack >= 0 ? SHENCHAO_TABLE[rack].cabinet_name : NULL;
}

/* cabinet_row_id: 0..6 (A=0..G=6).  Same value = same row (up to 3584 nodes). Returns -1 on failure. */
static inline int shenchao_cabinet_row_id(const char *hostname)
{
    int rack = shenchao_rack_id(hostname);
    return rack >= 0 ? SHENCHAO_TABLE[rack].cabinet_row_id : -1;
}

/* cabinet_row_name: e.g. "A". Returns NULL on failure. */
static inline const char *shenchao_cabinet_row_name(const char *hostname)
{
    int row = shenchao_cabinet_row_id(hostname);
    return row >= 0 ? SHENCHAO_ROW_NAMES[row] : NULL;
}
