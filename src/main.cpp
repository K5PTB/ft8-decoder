// ft8dec: an FT8/FT4 decoder that speaks the receive side of WSJT-X 3.3's wsjt-codec protocol (doc/codec in WSJT-X):
// an 8-byte header, then frames on stdin (type byte, 32-bit little-endian length, body; 1 = int16 audio, 2 = JSON
// control), JSON lines on stdout. Implemented: configure (mode, trperiod, depth, nfa, nfb, rxfreq, tx_audio_offset_hz,
// mycall, mygrid, his_call, his_grid, qso_progress_state, utc, ft8_ap_on, ap_cq_only, ap_width_hz, ft8_threads, multithreaded_ft8,
// live_audio, busy_events), flush, discontinuity, cancel, halt; output lines ready, decode, decode_finished, busy,
// pass_skipped, error. Everything else is ignored. With live_audio, FT8 decodes at WSJT-X's stages (41, 47, 50).
#include "ft4.h"
#include "ft8.h"

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif
#include <algorithm>
#include <atomic>
#include <cctype>
#include <condition_variable>
#include <deque>
#include <mutex>
#include <set>
#include <thread>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <type_traits>
#include <string>
#include <vector>

namespace {

// A flat JSON object: strings, numbers and booleans are kept as text.
std::map<std::string, std::string> parseFlat(const std::string& s, bool& ok)
{
    std::map<std::string, std::string> m;
    size_t i = 0;
    auto ws = [&] { while (i < s.size() && std::isspace((unsigned char)s[i])) ++i; };
    auto str = [&](std::string& out) {
        if (i >= s.size() || s[i] != '"') return false;
        ++i;
        while (i < s.size() && s[i] != '"') {
            if (s[i] == '\\' && i + 1 < s.size()) {
                ++i;
                const char c = s[i];
                if (c == 'u' && i + 4 < s.size()) { out += '?'; i += 4; }
                else out += c == 'n' ? '\n' : c == 't' ? '\t' : c;
            } else out += s[i];
            ++i;
        }
        if (i >= s.size()) return false;
        ++i;
        return true;
    };
    ok = false;
    ws();
    if (i >= s.size() || s[i] != '{') return m;
    ++i;
    for (;;) {
        ws();
        if (i < s.size() && s[i] == '}') { ok = true; return m; }
        std::string k, v;
        if (!str(k)) return m;
        ws();
        if (i >= s.size() || s[i] != ':') return m;
        ++i;
        ws();
        if (i < s.size() && s[i] == '"') {
            if (!str(v)) return m;
        } else {
            int depth = 0;
            while (i < s.size() && (depth > 0 || (s[i] != ',' && s[i] != '}'))) {
                if (s[i] == '[' || s[i] == '{') ++depth;
                if (s[i] == ']' || s[i] == '}') --depth;
                v += s[i++];
            }
            while (!v.empty() && std::isspace((unsigned char)v.back())) v.pop_back();
        }
        m[k] = v;
        ws();
        if (i < s.size() && s[i] == ',') { ++i; continue; }
    }
}

std::string jstr(const std::string& s)
{
    std::string o = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') o += '\\';
        if ((unsigned char)c < 0x20) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o += b; continue; }
        o += c;
    }
    return o + "\"";
}

// Output lines: the decode worker and the reader both write, one whole line at a time.
std::mutex outMu;
void say(const std::string& line)
{
    std::lock_guard<std::mutex> lock(outMu);
    std::fputs(line.c_str(), stdout);
    std::fputc('\n', stdout);
    std::fflush(stdout);
}

template <typename... A> std::string fmt(const char* f, A... a)
{
    char b[1024];
    std::snprintf(b, sizeof b, f, a...);
    return b;
}

// A message as WSJT-X compares it within a period: without angle brackets.
std::string sameKey(const std::string& m)
{
    std::string k;
    for (char c : m)
        if (c != '<' && c != '>') k += c;
    return k;
}

constexpr int kHsym = 3456;   // samples in WSJT-X's half-symbol step (0.288 s)

// One decode to run: a stage of a period, with the settings as they were when its audio was in.
struct Job {
    std::string mode, label;
    std::vector<float> audio;
    long slot = 0, period = 0;
    int stage = 50;      // the half-symbol the stage stops at, as wsjt-codec's `pass`
    int stop = 0;        // FT8: samples an early stage decodes, 0 for the final
    bool final = true;
    bool busyLines = false;
    dec::Ft8Options opt;
    dec::Station st;
};

// Runs jobs one at a time on its own thread, so audio keeps coming in while a stage decodes.
class Worker {
public:
    Worker() : t_([this] { loop(); }) {}
    ~Worker()
    {
        { std::lock_guard<std::mutex> l(mu_); quit_ = true; }
        cv_.notify_all();
        t_.join();
    }
    void add(Job j)
    {
        if (j.final) cancel_ = true;   // an early stage still running stops at its next pass
        { std::lock_guard<std::mutex> l(mu_); q_.push_back(std::move(j)); }
        cv_.notify_all();
    }
    bool busy()
    {
        std::lock_guard<std::mutex> l(mu_);
        return running_ || !q_.empty();
    }
    void wait()
    {
        std::unique_lock<std::mutex> l(mu_);
        done_.wait(l, [&] { return !running_ && q_.empty(); });
    }

private:
    void loop()
    {
        for (;;) {
            Job j;
            {
                std::unique_lock<std::mutex> l(mu_);
                cv_.wait(l, [&] { return quit_ || !q_.empty(); });
                if (q_.empty()) return;
                j = std::move(q_.front());
                q_.pop_front();
                running_ = true;
                if (!j.final) cancel_ = false;
            }
            run(j);
            bool idle;
            {
                std::lock_guard<std::mutex> l(mu_);
                running_ = false;
                idle = q_.empty();
            }
            if (idle && j.busyLines) say("{\"v\":1,\"t\":\"busy\",\"busy\":false}");
            done_.notify_all();
        }
    }
    void run(const Job& j)
    {
        if (j.busyLines)
            say(fmt("{\"v\":1,\"t\":\"busy\",\"busy\":true,\"mode\":%s,\"period_end\":%s,\"nzhsym\":%d}", jstr(j.mode).c_str(),
                    jstr(j.label).c_str(), j.stage));
        if (j.period != period_) { period_ = j.period; sent_.clear(); decoded_ = 0; }
        int n = 0;
        auto put = [&](const auto& r) {
            if (!sent_.insert(sameKey(r.message)).second) return;   // the period sent it at an earlier stage
            ++n;
            say(fmt("{\"v\":1,\"t\":\"decode\",\"mode\":%s,\"time\":%s,\"snr\":%d,\"dt\":%.3f,\"freq\":%d,\"message\":%s,"
                    "\"ap\":%d,\"hard\":%d,\"pass\":%d,\"step\":%d}",
                    jstr(j.mode).c_str(), jstr(j.label).c_str(), r.snr, r.dt, int(std::lround(r.hz)), jstr(r.message).c_str(),
                    std::min(r.ap, 9), r.hardErrors, j.stage, r.pass));   // 9: the DX station to others (34 to 36 inside); one digit, as jt9's
        };
        if (j.mode == "FT8") {
            static const bool atOnce = [] { const char* e = std::getenv("FT8DEC_SOFAR"); return e && *e == '0'; }();
            dec::Ft8Decoder::SoFar sofar;
            if (!atOnce) sofar = [&](const std::vector<dec::Ft8Decode>& v) { for (const auto& r : v) put(r); };
            for (const auto& r : ft8_.decode(j.audio.data(), j.slot, j.opt, j.st, j.stop, &cancel_, sofar)) put(r);
        } else if (j.mode == "FT4") {
            for (const auto& r : ft4_.decode(j.audio.data(), j.slot, j.opt, j.st)) put(r);
        } else {
            say(fmt("{\"v\":1,\"t\":\"error\",\"msg\":\"mode %s is not decoded\"}", j.mode.c_str()));
        }
        decoded_ += n;
        if (!j.final) return;
        say(fmt("{\"v\":1,\"t\":\"decode_finished\",\"mode\":%s,\"time\":%s,\"period_end\":%s,\"decodes\":%d}",
                jstr(j.mode).c_str(), jstr(j.label).c_str(), jstr(j.label).c_str(), decoded_));
        decoded_ = 0;
    }

    std::mutex mu_;
    std::condition_variable cv_, done_;
    std::deque<Job> q_;
    bool running_ = false, quit_ = false;
    std::atomic<bool> cancel_{false};
    // the worker's own: the decoders and what the period has sent
    dec::Ft8Decoder ft8_;
    dec::Ft4Decoder ft4_;
    long period_ = -1;
    int decoded_ = 0;
    std::set<std::string> sent_;
    std::thread t_;
};

struct Session {
    std::string mode = "FT8";
    double trperiod = 15;
    dec::Ft8Options opt;
    dec::Station st;
    int threads = 0;          // ft8_threads: 0 = every core
    bool multithread = true;  // multithreaded_ft8: off = one thread (the decodes are the same, only slower)
    bool live = false;        // live_audio: stages at WSJT-X's stop points as the audio comes, else one decode a period
    bool busyLines = false;   // busy_events
    bool fileStages = false;  // FT8DEC_STAGES: the live stages from a file too (to measure them)
    int liveFinal = 50;       // FT8DEC_LIVE_FINAL: the half-symbol of the live final (WSJT-X's 50, 14.4 s)
    std::string label = "000000";
    std::vector<float> audio;
    long slot = 0, period = 0;
    size_t next = 0;          // the next stage of this period, in schedule()
    Worker worker;

    size_t periodSamples() const { return size_t(std::lround(trperiod * 12000)); }

    // Where each stage of a period stops, in half-symbols; the last is the final. 0: at the period's end.
    std::vector<int> schedule() const
    {
        if (mode == "FT4") return {live ? 21 : 0};
        if (live) return {41, 47, liveFinal};
        if (fileStages) return {41, 47, 0};
        return {0};
    }

    void enqueue(int stage, bool final)
    {
        Job j;
        j.mode = mode;
        j.label = label;
        j.slot = slot;
        j.period = period;
        j.final = final;
        j.busyLines = busyLines && live;
        j.opt = opt;
        j.st = st;
        const size_t need = mode == "FT8" ? 180000 : 90000;
        j.audio = audio;
        if (stage > 0 && size_t(stage) * kHsym < j.audio.size()) j.audio.resize(size_t(stage) * kHsym);   // what WSJT-X has then
        j.audio.resize(std::max(need, j.audio.size()), 0.f);
        j.stage = stage > 0 ? stage : (mode == "FT4" ? 21 : 50);
        j.stop = final ? 0 : stage * kHsym;
        if (final && mode == "FT8" && stage > 0 && stage < 50) j.stop = stage * kHsym;
        worker.add(std::move(j));
        if (!live) worker.wait();   // from a file: in order, never skipped
    }

    // Audio has grown: run each stage whose audio is now in.
    void stages()
    {
        const std::vector<int> sch = schedule();
        while (next < sch.size()) {
            const bool final = next + 1 == sch.size();
            const size_t at = sch[next] > 0 ? size_t(sch[next]) * kHsym : periodSamples();
            if (audio.size() < at) return;
            if (!final && live && worker.busy()) {   // as WSJT-X, an early pass a busy decoder would not start
                say(fmt("{\"v\":1,\"t\":\"pass_skipped\",\"mode\":%s,\"period_end\":%s,\"nzhsym\":%d,\"reason\":\"busy\"}",
                        jstr(mode).c_str(), jstr(label).c_str(), sch[next]));
            } else {
                enqueue(sch[next], final);
            }
            ++next;
        }
    }

    bool finalSent() const { return next >= schedule().size(); }

    void newPeriod()
    {
        audio.clear();
        next = 0;
        ++period;
    }

    // flush, halt, the end of input: the period's audio so far decodes, if its final has not run.
    void decodeNow()
    {
        if (!audio.empty() && !finalSent()) enqueue(0, true);
        if (!audio.empty()) { newPeriod(); ++slot; }
    }

    void samples(const int16_t* v, size_t n)
    {
        const size_t per = periodSamples();
        for (size_t i = 0; i < n; ++i) {
            audio.push_back(float(v[i]));
            if (audio.size() >= per) {
                stages();
                if (!finalSent()) enqueue(0, true);
                newPeriod();
                ++slot;
            }
        }
        stages();
    }

    void configure(const std::map<std::string, std::string>& m)
    {
        auto num = [&](const char* k, auto& v) {
            auto it = m.find(k);
            if (it != m.end() && !it->second.empty()) v = static_cast<std::remove_reference_t<decltype(v)>>(std::atof(it->second.c_str()));
        };
        auto txt = [&](const char* k, std::string& v) {
            auto it = m.find(k);
            if (it != m.end()) {
                v = it->second;
                for (char& c : v) c = char(std::toupper((unsigned char)c));
                while (!v.empty() && v.back() == ' ') v.pop_back();
            }
        };
        auto flag = [&](const char* k, bool& v) {
            auto it = m.find(k);
            if (it != m.end()) v = it->second == "true";
        };
        const std::string wasMode = mode;
        const double wasPeriod = trperiod;
        if (m.count("mode")) { mode = m.at("mode"); trperiod = mode == "FT4" ? 7.5 : 15; }
        num("trperiod", trperiod);
        // A change of mode or period drops the period in flight, as wsjt-codec does.
        if ((mode != wasMode || trperiod != wasPeriod) && !audio.empty()) newPeriod();
        num("depth", opt.depth);
        opt.depth = std::max(1, std::min(3, opt.depth & 3 ? opt.depth & 3 : 3));
        num("nfa", opt.lowHz);
        num("nfb", opt.highHz);
        opt.lowHz = std::max(100, std::min(4800, opt.lowHz));
        opt.highHz = std::max(opt.lowHz + 100, std::min(4900, opt.highHz));
        if (m.count("rxfreq")) { num("rxfreq", st.rxHz); st.txHz = st.rxHz; }
        num("tx_audio_offset_hz", st.txHz);
        txt("mycall", st.myCall);
        txt("mygrid", st.myGrid);
        txt("his_call", st.hisCall);
        txt("his_grid", st.hisGrid);
        num("qso_progress_state", st.progress);
        flag("ft8_ap_on", opt.ap);
        flag("ap_cq_only", opt.apCqOnly);
        num("ap_width_hz", opt.apWidthHz);
        num("ft8_threads", threads);
        threads = std::max(0, std::min(64, threads));
        flag("multithreaded_ft8", multithread);
        opt.threads = multithread ? threads : 1;
        const bool wasLive = live;
        flag("live_audio", live);
        if (live != wasLive && !audio.empty() && !finalSent()) newPeriod();   // as wsjt-codec: a new input
        flag("busy_events", busyLines);
        auto it = m.find("utc");
        if (it != m.end()) {
            std::string u;
            for (char c : it->second)
                if (std::isdigit((unsigned char)c)) u += c;
            if (u.size() == 6) {
                label = u;
                const long secs = std::stol(u.substr(0, 2)) * 3600 + std::stol(u.substr(2, 2)) * 60 + std::stol(u.substr(4, 2));
                // Labels are whole seconds, FT4 slots start on half seconds: 22 (truncated) and 23 (rounded) are 22.5
                slot = long(std::floor((secs + 0.5) / trperiod));
            }
        }
    }
};

bool readAll(void* p, size_t n)
{
    return std::fread(p, 1, n, stdin) == n;
}

}  // namespace

#ifndef FT8DEC_VERSION
#define FT8DEC_VERSION "unknown"
#endif

int main(int argc, char** argv)
{
    for (int i = 1; i < argc; ++i)
        if (std::strcmp(argv[i], "-v") == 0 || std::strcmp(argv[i], "--version") == 0) {
            std::printf("ft8dec %s\n", FT8DEC_VERSION);
            return 0;
        }
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);    // frames, not text
    _setmode(_fileno(stdout), _O_BINARY);
#endif
    unsigned char hdr[8];
    if (!readAll(hdr, 8) || std::memcmp(hdr, "WSJT", 4) != 0 || hdr[4] != 0 || hdr[5] != 1 || hdr[6] != 12 || hdr[7] != 0) {
        std::printf("{\"v\":1,\"t\":\"error\",\"msg\":\"bad session header\"}\n");
        return 1;
    }
    say(fmt("{\"v\":1,\"t\":\"ready\",\"modes\":[\"FT8\",\"FT4\"],\"encodes\":[],\"protocol\":1,\"decoder\":\"ft8dec\","
            "\"version\":\"%s\",\"live_audio\":true}", FT8DEC_VERSION));
    Session s;
    if (const char* e = std::getenv("FT8DEC_STAGES")) s.fileStages = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_LIVE_FINAL")) s.liveFinal = std::clamp(std::atoi(e), 42, 52);
    // Experiments: settings from the environment.
    auto envNum = [](const char* k, auto& v) {
        if (const char* e = std::getenv(k)) v = static_cast<std::remove_reference_t<decltype(v)>>(std::atof(e));
    };
    envNum("FT8DEC_FAST_ABOVE", s.opt.fastAbove);
    envNum("FT8DEC_FAST_FILTER", s.opt.fastFilter);
    envNum("FT8DEC_EXTRA", s.opt.extraPasses);
    if (const char* e = std::getenv("FT8DEC_REFINE")) s.opt.refine = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_A7")) s.opt.a7 = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_A8")) s.opt.a8 = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_CARRIERS")) s.opt.carriers = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_COMBINE")) s.opt.combine = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_EARLY")) s.opt.earlyPass = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_LATE")) s.opt.latePass = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_DEEP")) s.opt.deep = std::atoi(e) != 0;
    envNum("FT8DEC_DEEP_SYNC", s.opt.deepSync);
    envNum("FT8DEC_DEEP_HARD", s.opt.deepMaxHard);
    if (const char* e = std::getenv("FT8DEC_LIKELIHOODS")) s.opt.likelihoods = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_FINESYNC")) s.opt.fineSync = std::atoi(e);
    if (const char* e = std::getenv("FT8DEC_ITERATIVE")) s.opt.iterative = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_APCHECK")) s.opt.apCheck = std::atoi(e);
    if (const char* e = std::getenv("FT8DEC_DT2")) s.opt.secondStart = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_DXTRACK")) s.opt.dxTrack = std::atoi(e) != 0;
    if (const char* e = std::getenv("FT8DEC_WEIGHTED")) s.opt.weighted = std::atoi(e);
    if (const char* e = std::getenv("FT8DEC_BOTH_RR73")) s.opt.bothRr73 = std::atoi(e) != 0;
    std::vector<char> body;
    for (;;) {
        unsigned char h[5];
        if (!readAll(h, 5)) break;
        const uint32_t len = uint32_t(h[1]) | uint32_t(h[2]) << 8 | uint32_t(h[3]) << 16 | uint32_t(h[4]) << 24;
        body.resize(len);
        if (len && !readAll(body.data(), len)) break;
        if (h[0] == 1) {
            if (len % 2) continue;
            std::vector<int16_t> v(len / 2);
            for (size_t i = 0; i < v.size(); ++i)
                v[i] = int16_t(uint16_t((unsigned char)body[2 * i]) | uint16_t((unsigned char)body[2 * i + 1]) << 8);
            s.samples(v.data(), v.size());
        } else if (h[0] == 2) {
            bool ok = false;
            const auto m = parseFlat(std::string(body.begin(), body.end()), ok);
            if (!ok) { say("{\"v\":1,\"t\":\"error\",\"msg\":\"bad control frame\"}"); continue; }
            const std::string t = m.count("t") ? m.at("t") : "";
            if (t == "configure") s.configure(m);
            else if (t == "flush") s.decodeNow();
            // the next sample starts a period; one whose final has not run ends without a decode, as in wsjt-codec
            else if (t == "discontinuity" || t == "cancel") { if (!s.audio.empty()) s.newPeriod(); }
            else if (t == "halt") break;
        }
    }
    s.decodeNow();
    s.worker.wait();
    return 0;
}
