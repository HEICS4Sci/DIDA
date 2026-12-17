/* Route check for the FusionEngine transport of GTC's 3stage grouping.
 *
 * For every virtual rank of a grid table, the plans that gtc_plan_build
 * derives (what src/trans_fe.cpp executes) must equal what the MPI transport
 * derives from the same all_colors / all_grids: the native setup of the
 * NN -> DA transfer, its revert into DA -> NN, and build_chain_actions. The
 * native code runs unchanged here on one MPI process with MPI_COMM_SELF as the
 * grid communicator, looping over all ranks.
 *
 * The program also prints every action (ROW lines). fe_prof/gtc3/plan_ref.py
 * generates the same lines from an independent Python port of the original
 * C++ and compares them, which checks the shared routing cores against the
 * code they were extracted from.
 *
 * usage: fe_route_check [--quiet]
 * exit: 0 when every rank of every built-in case agrees */

#include <mpi.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "gtc_plan.h"
#include "trans.h"

namespace {

const int DA_COLOR = 10000;
const int NN_COLOR = 10001;
const int ELEM = 4;

struct Case {
    const char *name;
    int da, nn;      /* ranks per task */
    int nx, ny, nz, nw;   /* global grid: lon, lat, levels, members */
};

/* "smoke" is the 100km coupled namelist: 256x128, 69 levels, 16 members,
 * 16 DA ranks on a 4x4 tile grid and 16 NN ranks with one member each. */
const Case CASES[] = {
    {"smoke", 16, 16, 256, 128, 69, 16},
    {"1+1", 1, 1, 8, 6, 3, 1},
    {"3+5", 3, 5, 40, 30, 7, 10},
    {"5+3", 5, 3, 40, 30, 7, 10},
    {"2+3 uneven", 2, 3, 33, 17, 4, 8},
    {"8+8 empty members", 8, 8, 32, 24, 5, 5},
    {"9+4", 9, 4, 45, 20, 6, 12},
    {"4+9", 4, 9, 24, 45, 6, 7},
};

struct Box {
    int color;
    int b[8];   /* xst xed yst yed zst zed wst wed */
};

/* DA ranks tile lon x lat (a square process grid when da is a perfect square,
 * otherwise one longitude strip each), NN ranks take the whole grid with a
 * member range each, empty when there are more NN ranks than members. */
std::vector<Box> make_boxes(const Case &c)
{
    std::vector<Box> boxes;
    int px = 0, py = 0;
    for (int s = 1; s * s <= c.da; s++)
        if (s * s == c.da) { px = s; py = s; }
    if (px * py != c.da) { px = c.da; py = 1; }
    const int xs = c.nx / px, xr = c.nx % px, ys = c.ny / py, yr = c.ny % py;
    for (int r = 0; r < c.da; r++) {
        const int cx = r % px, cy = r / px;
        Box box;
        box.color = DA_COLOR;
        box.b[0] = cx < xr ? cx * (xs + 1) + 1 : cx * xs + xr + 1;
        box.b[1] = cx < xr ? box.b[0] + xs : box.b[0] + xs - 1;
        box.b[2] = cy < yr ? cy * (ys + 1) + 1 : cy * ys + yr + 1;
        box.b[3] = cy < yr ? box.b[2] + ys : box.b[2] + ys - 1;
        box.b[4] = 1; box.b[5] = c.nz; box.b[6] = 1; box.b[7] = c.nw;
        boxes.push_back(box);
    }
    const int ms = c.nw / c.nn, mr = c.nw % c.nn;
    for (int j = 0; j < c.nn; j++) {
        Box box;
        box.color = NN_COLOR;
        box.b[0] = 1; box.b[1] = c.nx; box.b[2] = 1; box.b[3] = c.ny;
        box.b[4] = 1; box.b[5] = c.nz;
        box.b[6] = j < mr ? j * (ms + 1) + 1 : j * ms + mr + 1;
        box.b[7] = j < mr ? box.b[6] + ms : box.b[6] + ms - 1;
        boxes.push_back(box);
    }
    return boxes;
}

typedef std::vector<int> Row;   /* plan stage dir me peer src dst count */

void push_rows(std::vector<Row> *rows, int plan, const gtc_trans_mstage *sm, int me)
{
    for (int s = 0; s < sm->num_stages; s++) {
        const gtc_mstage_stage_info &st = sm->stages[s];
        for (size_t i = 0; i < st.sends.size(); i++) {
            const gtc_mstage_action &a = st.sends[i];
            rows->push_back({plan, s, 1, me, a.peer_rank, a.src_rank, a.dst_rank, a.payload_count});
        }
        for (size_t i = 0; i < st.recvs.size(); i++) {
            const gtc_mstage_action &a = st.recvs[i];
            rows->push_back({plan, s, 2, me, a.peer_rank, a.src_rank, a.dst_rank, a.payload_count});
        }
    }
}

/* What the MPI transport builds for rank r of this table. */
std::vector<Row> native_rows(const std::vector<int> &table, int world, int r)
{
    gtc_grid *grid = (gtc_grid *)calloc(1, sizeof(gtc_grid));
    if (!grid) { fprintf(stderr, "calloc failed\n"); exit(2); }
    grid->comm = MPI_COMM_SELF;
    grid->my_color = table[(size_t)r * 9];
    grid->my_rank = r;
    grid->xst = table[(size_t)r * 9 + 1]; grid->xed = table[(size_t)r * 9 + 2];
    grid->yst = table[(size_t)r * 9 + 3]; grid->yed = table[(size_t)r * 9 + 4];
    grid->zst = table[(size_t)r * 9 + 5]; grid->zed = table[(size_t)r * 9 + 6];
    grid->wst = table[(size_t)r * 9 + 7]; grid->wed = table[(size_t)r * 9 + 8];
    grid->nx = grid->xed - grid->xst + 1;
    grid->ny = grid->yed - grid->yst + 1;
    grid->nz = grid->zed - grid->zst + 1;
    grid->nw = grid->wed - grid->wst + 1;
    gtc_grid_finish(grid, table.data(), world);

    const std::string style =
        "3stage+fastsetup+ondemandbuffer+color:" + std::to_string(DA_COLOR) + "+window:8";
    gtc_trans *tn = (gtc_trans *)calloc(1, sizeof(gtc_trans));
    gtc_trans *td = (gtc_trans *)calloc(1, sizeof(gtc_trans));
    tn->mode = GTC_MODE_MSTAGE;
    tn->sender_color = NN_COLOR;
    tn->recv_color = DA_COLOR;
    tn->grid = grid;
    tn->sm = gtc_trans_mstage_create();
    tn->sm->style_name = style;
    gtc_trans_mstage_set_style_int(tn, 99);
    gtc_trans_setup(tn);
    td->mode = GTC_MODE_MSTAGE;
    td->sender_color = DA_COLOR;
    td->recv_color = NN_COLOR;
    td->grid = grid;
    td->sm = gtc_trans_mstage_create();
    gtc_trans_mstage_set_style_int(td, 98);
    gtc_trans_setup_revert(td, tn);

    std::vector<Row> rows;
    push_rows(&rows, GTC_FE_PLAN_N2D, tn->sm, r);
    push_rows(&rows, GTC_FE_PLAN_D2N, td->sm, r);
    gtc_trans_destroy(tn);
    gtc_trans_destroy(td);
    gtc_grid_destroy(grid);
    return rows;
}

std::vector<Row> plan_rows(const std::vector<int> &colors, const std::vector<int> &grids,
                           const Case &c, int r)
{
    gtc_plan plan;
    const int rc = gtc_plan_build(&plan, colors.data(), grids.data(), c.da + c.nn, r, c.da, c.nn,
                                  DA_COLOR, NN_COLOR, ELEM);
    if (rc != GTC_FE_OK) { fprintf(stderr, "gtc_plan_build failed with %d\n", rc); exit(2); }
    std::vector<gtc_plan_edge> edges;
    gtc_plan_edges(plan, &edges);
    std::vector<Row> rows;
    for (size_t i = 0; i < edges.size(); i++) {
        const gtc_plan_edge &e = edges[i];
        rows.push_back({e.plan, e.stage, e.dir, e.me, e.peer, e.src, e.dst, e.count});
    }
    /* A rank that forwards to itself takes the same elements back. */
    int bad = 0;
    for (int p = 0; p < 2; p++) {
        const gtc_trans_mstage *sm = p == 0 ? plan.n2d : plan.d2n;
        for (int s = 0; s < sm->num_stages; s++) {
            long long sent = -1, taken = -1;
            for (size_t i = 0; i < sm->stages[s].send_peers.size(); i++)
                if (sm->stages[s].send_peers[i].peer_rank == r) sent = sm->stages[s].send_peers[i].total_count;
            for (size_t i = 0; i < sm->stages[s].recv_peers.size(); i++)
                if (sm->stages[s].recv_peers[i].peer_rank == r) taken = sm->stages[s].recv_peers[i].total_count;
            if (sent != taken) bad++;
        }
    }
    gtc_plan_clear(&plan);
    if (bad) { fprintf(stderr, "rank %d forwards to itself asymmetrically\n", r); exit(2); }
    return rows;
}

std::string row_text(const Row &row)
{
    std::string text;
    char part[32];
    for (size_t i = 0; i < row.size(); i++) {
        snprintf(part, sizeof part, "%s%d", i ? " " : "", row[i]);
        text += part;
    }
    return text;
}

}  // namespace

int main(int argc, char **argv)
{
    int provided = 0;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
    int size = 0;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (size != 1) {
        fprintf(stderr, "fe_route_check runs on exactly one MPI process\n");
        MPI_Finalize();
        return 2;
    }
    const bool quiet = argc > 1 && !strcmp(argv[1], "--quiet");
    int mismatches = 0, cases = 0;
    for (size_t k = 0; k < sizeof CASES / sizeof CASES[0]; k++) {
        const Case &c = CASES[k];
        const int world = c.da + c.nn;
        const std::vector<Box> boxes = make_boxes(c);
        std::vector<int> colors(world), grids((size_t)world * 8, 0), table((size_t)world * 9, 0);
        for (int r = 0; r < world; r++) {
            colors[r] = boxes[r].color;
            table[(size_t)r * 9] = boxes[r].color;
            for (int d = 0; d < 8; d++) {
                grids[(size_t)r * 8 + d] = boxes[r].b[d];
                table[(size_t)r * 9 + 1 + d] = boxes[r].b[d];
            }
        }
        long long rows = 0, chains = 0;
        int bad = 0;
        printf("CASE %s world %d da %d nn %d nx %d ny %d nz %d nw %d\n", c.name, world, c.da, c.nn,
               c.nx, c.ny, c.nz, c.nw);
        for (int r = 0; r < world; r++) {
            const std::vector<Row> native = native_rows(table, world, r);
            const std::vector<Row> plan = plan_rows(colors, grids, c, r);
            if (native != plan) {
                bad++;
                std::vector<Row> a = native, b = plan;
                std::sort(a.begin(), a.end());
                std::sort(b.begin(), b.end());
                fprintf(stderr, "route mismatch rank %d: %zu native vs %zu plan rows (%s)\n", r,
                        native.size(), plan.size(), a == b ? "same rows, other order" : "different rows");
                for (size_t i = 0; i < a.size() && i < 32; i++)
                    fprintf(stderr, "  native %-40s plan %s\n", row_text(a[i]).c_str(),
                            i < b.size() ? row_text(b[i]).c_str() : "-");
            }
            for (size_t i = 0; i < plan.size(); i++) {
                if (plan[i][0] == 0 && plan[i][1] == 0 && plan[i][2] == 1) chains++;
                if (!quiet) printf("ROW %d %s\n", r, row_text(plan[i]).c_str());
            }
            rows += (long long)plan.size();
        }
        printf("SUMMARY %s ranks %d rows %lld chains %lld mismatches %d\n", c.name, world, rows,
               chains, bad);
        mismatches += bad;
        cases++;
    }
    printf("ROUTE_CHECK cases %d mismatches %d\n", cases, mismatches);
    fflush(stdout);
    MPI_Finalize();
    return mismatches ? 1 : 0;
}
