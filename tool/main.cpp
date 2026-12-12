#include "path.hpp"

// If even the best path is empty, retain the strongest available ORF.
// This is a last resort for very small or compositionally atypical inputs.
static void single_call(vector<Contig> &cs, const vector<Part> &parts,
                        const vector<int> &first, const vector<Model> &models) {
    for (const auto &c : cs) if (!c.calls.empty()) return;
    int index = -1;
    Gene best{};
    float top = -1e30f;
    for (int i = 0; i < int(cs.size()); ++i) {
        const auto &c = cs[i];
        const auto &m = models[c.bin];
        for (int j = first[i]; j < first[i+1]; ++j) {
            for (auto o : parts[j].orfs) {
                auto v = c.bases(o.rev);
                float score = 0;
                for (int a = o.end-(o.partial ? 6 : 9); a >= o.begin; a -= 3) {
                    if ((start(v[a]) || a < 3) && o.end-a >= 75 && score > top) {
                        top = score;
                        index = i;
                        best = c.gene(o.rev,a,o.end,o.partial,score);
                    }
                    score += m.w[64*v[a]+v[a+3]];
                }
            }
        }
    }
    if (index >= 0) cs[index].calls.push_back(best);
}

static bool write_gff(const char *filename, const vector<Contig> &cs) {
    FILE *fo = fopen(filename,"w");
    if (!fo) return false;
    fprintf(fo,"##gff-version 3\n");
    int id = 0;
    for (const auto &c : cs) {
        for (auto &g : c.calls) {
            fprintf(fo,"%s\tRivulet\tCDS\t%d\t%d\t%.2f\t%c\t0\tID=cds%d%s\n",
                    c.name.c_str(),g.l+1,g.r,g.score,g.rev ? '-' : '+',++id,
                    g.open5 || g.open3 ? ";partial=true" : "");
        }
    }
    bool ok = !ferror(fo);
    return fclose(fo)==0 && ok;
}

int main(int argc, char **argv) {
    if (argc != 4) {
        fprintf(stderr,"Usage: run.sh genome.fna out.gff3 threads\n");
        return 1;
    }
    double time = omp_get_wtime();
    auto mark = [&](const char *what) {
        if (trace) {
            fprintf(stderr,"%s %.2f ms\n",what,(omp_get_wtime()-time)*1000);
            time=omp_get_wtime();
        }
    };
    auto cs = readfile(argv[1]);
    int64_t n = 0;
    for (auto &c : cs) n += c.n;
    if (!n) {
        fprintf(stderr,"No sequence found in %s\n",argv[1]);
        return 1;
    }
    int threads = min<int>(max(1,atoi(argv[3])), 1+n/265000+(n>=550000));
    omp_set_num_threads(threads);

    // Keep contiguous ranges of pieces for each input contig.
    vector<Piece> work;
    vector<int> first;
    for (auto &c : cs) {
        first.push_back(work.size());
        int k = 1 + c.n/54000;
        for (int i = 0; i < k; ++i) {
            int a = int64_t(i)*c.n/k, b = int64_t(i+1)*c.n/k;
            work.push_back({&c,a,b});
        }
    }
    first.push_back(work.size());
    int count = work.size();
    mark("read");

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) work[i].encode();
    int bins = partition_input(cs,n);
    mark("encode and partition");

    // Thread-local integer counts are reduced into the first slot per bin.
    // No training stage depends on worker arrival order.
    vector<Survey> surveys(threads*bins);
    vector<Model> models(bins);
    vector<Counts> seeds(threads*bins);
    vector<Part> parts(count);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) {
        int b = work[i].c->bin;
        surveys[b+bins*omp_get_thread_num()].add(work[i]);
    }
    for (int b = 0; b < bins; ++b) {
        for (int j = 1; j < threads; ++j) surveys[b].merge(surveys[j*bins+b]);
        models[b].setup(surveys[b],n<210000);
    }
    mark("survey");

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) {
        int b = work[i].c->bin;
        parts[i].collect(work[i],models[b],seeds[b+bins*omp_get_thread_num()]);
    }
    for (int b = 0; b < bins; ++b) {
        for (int j = 1; j < threads; ++j) seeds[b].merge(seeds[j*bins+b]);
        models[b].fit(surveys[b],seeds[b]);
    }
    mark("initial coding model");

    vector<Training> teach(threads*bins);
    vector<Starts> startmodels(bins);
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) {
        int b = work[i].c->bin;
        teach[b+bins*omp_get_thread_num()].learn(work[i],parts[i],models[b]);
    }
    for (int b = 0; b < bins; ++b) {
        for (int j = 1; j < threads; ++j) teach[b].merge(teach[j*bins+b]);
        startmodels[b].fit(teach[b],surveys[b]);
        if (!models[b].phage) models[b].fit(surveys[b],teach[b].pairs);
    }
    mark("start training and coding refinement");

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < count; ++i) {
        int b = work[i].c->bin;
        enumerate(work[i],parts[i],models[b],startmodels[b]);
    }
    mark("enumerate");

    // Resolve overlaps on the whole contig, including across piece seams.
    #pragma omp parallel for schedule(dynamic,4) if(cs.size()>4)
    for (int i = 0; i < int(cs.size()); ++i) {
        int b = cs[i].bin;
        auto &a = parts[first[i]].candidates;
        if (first[i]+1 < first[i+1]) {
            size_t length = 0;
            for (int j = first[i]; j < first[i+1]; ++j)
                length += parts[j].candidates.size();
            a.reserve(length);
            for (int j = first[i]+1; j < first[i+1]; ++j) {
                auto &v = parts[j].candidates;
                a.insert(a.end(),v.begin(),v.end());
            }
        }
        select_genes(cs[i],models[b],a);
        if (models[b].phage)
            find_embedded(cs[i],startmodels[b],parts,first[i],first[i+1]);
    }
    single_call(cs,parts,first,models);
    mark("path selection");
    return write_gff(argv[2],cs) ? 0 : 1;
}
