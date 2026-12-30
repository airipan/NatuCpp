// natucpp: a CSV of thorax input to a CSV of displacements in millimetres.
#include <algorithm>
#include <array>
#include <cctype>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

#include "natucpp/natucpp.hpp"

namespace {

constexpr const char* USAGE =
    R"(usage: natucpp INPUT --volume ML --adult [options]

  INPUT             CSV with the header t,fx,fy,fz,wx,wy,wz,ax,ay,az,p (- for stdin)
  -o, --output F    output CSV (default: -, stdout)
  --volume ML       one breast: 100, 200, 300, 400, 534.21, 635.07, 743.54, 859.93 or 984.55
  --condition C     none (default), bra, sports or bikini
  --side S          L (default) or R
  --softness X      1 (standard) to 2: larger = stronger sway
  --damping X       1 (standard) down to 0.25: smaller = longer sway
  --adult           required: confirms that the body is an adult
  -h, --help        show this text
  -V, --version     show the version
)";

constexpr std::array<const char*, 11> COLUMNS = {"t",  "fx", "fy", "fz", "wx", "wy",
                                                 "wz", "ax", "ay", "az", "p"};

struct ClosedPipe {};  // the reader of the output went away; there is nobody left to tell

[[noreturn]] void fail(const std::string& message) { throw std::runtime_error(message); }

std::string joined_columns() {
    std::string out;
    for (const char* c : COLUMNS) out += (out.empty() ? "" : ",") + std::string(c);
    return out;
}

// A whole decimal number, "inf" or "nan". Unlike strtod, takes no hexadecimal and no rest.
std::optional<double> parse_number(std::string_view text) {
    std::string s(text), word;
    for (char ch : s) word += static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    if (!word.empty() && (word[0] == '+' || word[0] == '-')) word.erase(0, 1);
    if (word != "inf" && word != "infinity" && word != "nan") {
        const auto digits = [&](std::size_t& i) {
            const std::size_t start = i;
            while (i < word.size() && word[i] >= '0' && word[i] <= '9') ++i;
            return i - start;
        };
        std::size_t i = 0, count = digits(i);
        if (i < word.size() && word[i] == '.') count += digits(++i);
        if (count == 0) return std::nullopt;
        if (i < word.size() && word[i] == 'e') {
            ++i;
            if (i < word.size() && (word[i] == '+' || word[i] == '-')) ++i;
            if (digits(i) == 0) return std::nullopt;
        }
        if (i != word.size()) return std::nullopt;
    }
    return std::strtod(s.c_str(), nullptr);
}

std::string_view trim(std::string_view s) {
    constexpr std::string_view SPACE = " \t\r\n\f\v";
    const std::size_t first = s.find_first_not_of(SPACE);
    if (first == s.npos) return {};
    return s.substr(first, s.find_last_not_of(SPACE) - first + 1);
}

struct Args {
    std::string input, output = "-";
    double volume = 0.0;
    natu::Condition condition = natu::Condition::None;
    natu::Options options;
    bool adult = false;
};

// Returns nullopt when there is nothing left to do (--help, --version).
std::optional<Args> parse_args(int argc, char** argv) {
    Args args;
    std::vector<std::string> seen;
    bool have_input = false, only_input = false;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (only_input || arg == "-" || arg.empty() || arg[0] != '-') {
            if (have_input) fail("unexpected argument " + arg);
            args.input = arg;
            have_input = true;
            continue;
        }
        if (arg == "--") {
            only_input = true;
            continue;
        }
        if (arg == "-h" || arg == "--help") {
            std::fputs(USAGE, stdout);
            return std::nullopt;
        }
        if (arg == "-V" || arg == "--version") {
            std::puts("natucpp 0.1.0");
            return std::nullopt;
        }
        const std::size_t equals = arg.find('=');
        std::string flag = arg.substr(0, equals);
        if (flag == "-o") flag = "--output";
        if (std::find(seen.begin(), seen.end(), flag) != seen.end()) fail(flag + " is given twice");
        seen.push_back(flag);

        const auto value = [&]() -> std::string {
            if (equals != std::string::npos) return arg.substr(equals + 1);
            if (++i >= argc) fail(flag + " needs a value");
            return argv[i];
        };
        const auto number = [&] {
            const std::string text = value();
            const std::optional<double> x = parse_number(text);
            if (!x) fail(flag + " is not a number: " + text);
            return *x;
        };
        if (flag == "--adult" && equals == std::string::npos) {
            args.adult = true;
        } else if (flag == "--output") {
            args.output = value();
        } else if (flag == "--volume") {
            args.volume = number();
        } else if (flag == "--softness") {
            args.options.softness = number();
        } else if (flag == "--damping") {
            args.options.damping = number();
        } else if (flag == "--condition") {
            args.condition = natu::condition_from_name(value());
        } else if (flag == "--side") {
            const std::string side = value();
            if (side != "L" && side != "R") fail("--side must be L or R: " + side);
            args.options.side = side == "L" ? natu::Side::Left : natu::Side::Right;
        } else {
            fail("unknown option " + arg + " (see natucpp --help)");
        }
    }
    if (!have_input) fail("no input file is given (see natucpp --help)");
    if (std::find(seen.begin(), seen.end(), "--volume") == seen.end())
        fail("--volume is required (see natucpp --help)");
    if (!args.adult) fail("this model is for adult bodies only; pass --adult to confirm");
    return args;
}

std::string read_all(const std::string& path) {
    std::FILE* f = path == "-" ? stdin : std::fopen(path.c_str(), "rb");
    if (!f) fail("cannot open " + path + ": " + std::strerror(errno));
    std::string text;
    std::array<char, 65536> buffer;
    while (const std::size_t n = std::fread(buffer.data(), 1, buffer.size(), f))
        text.append(buffer.data(), n);
    const bool bad = std::ferror(f) != 0;
    const int error = errno;
    if (f != stdin) std::fclose(f);
    if (bad) fail("cannot read " + path + ": " + std::strerror(error));
    return text;
}

// CSV with optional double quotes. Lines may end in LF, CRLF or CR; empty lines are skipped.
std::vector<std::vector<std::string>> parse_csv(std::string_view text) {
    if (text.substr(0, 3) == "\xEF\xBB\xBF") text.remove_prefix(3);  // UTF-8 byte order mark
    std::vector<std::vector<std::string>> records;
    std::vector<std::string> record;
    std::string cell;
    bool quoted = false, any = false;  // any: this line has at least one character
    const auto end_line = [&] {
        if (any) {
            record.push_back(std::move(cell));
            records.push_back(std::move(record));
        }
        record.clear();
        cell.clear();
        any = false;
    };
    for (std::size_t i = 0; i < text.size(); ++i) {
        const char ch = text[i];
        if (quoted) {
            if (ch != '"') {
                cell += ch;
            } else if (i + 1 < text.size() && text[i + 1] == '"') {
                cell += '"';
                ++i;
            } else {
                quoted = false;
            }
        } else if (ch == '\n' || ch == '\r') {
            end_line();
        } else {
            any = true;
            if (ch == ',') {
                record.push_back(std::move(cell));
                cell.clear();
            } else if (ch == '"' && cell.empty()) {
                quoted = true;
            } else {
                cell += ch;
            }
        }
    }
    end_line();
    return records;
}

struct Row {
    double t;
    natu::Drive drive;
    double arm;
};

std::vector<Row> read_rows(const std::string& path) {
    const auto records = parse_csv(read_all(path));
    const std::vector<std::string> header = records.empty() ? std::vector<std::string>{} : records[0];
    std::array<std::size_t, COLUMNS.size()> index{};
    std::string missing;
    for (std::size_t c = 0; c < COLUMNS.size(); ++c) {
        // A repeated column takes its last value, as in NatuPy.
        const auto at = std::find(header.rbegin(), header.rend(), COLUMNS[c]);
        if (at == header.rend())
            missing += (missing.empty() ? "" : ",") + std::string(COLUMNS[c]);
        else
            index[c] = static_cast<std::size_t>(header.rend() - at) - 1;
    }
    if (!missing.empty())
        fail("the header needs the columns " + joined_columns() + "; missing " + missing);
    if (records.size() < 3)
        fail("the input needs at least two rows and the columns " + joined_columns());

    std::vector<Row> rows;
    rows.reserve(records.size() - 1);
    for (std::size_t r = 1; r < records.size(); ++r) {
        const std::string where = "row " + std::to_string(r) + ": ";
        std::array<double, COLUMNS.size()> x{};
        for (std::size_t c = 0; c < COLUMNS.size(); ++c) {
            if (index[c] >= records[r].size())
                fail(where + "no value for the column " + COLUMNS[c]);
            const std::string& cell = records[r][index[c]];
            const std::optional<double> value = parse_number(trim(cell));
            if (!value || !std::isfinite(*value))
                fail(where + COLUMNS[c] + " is not a finite number: \"" + cell + "\"");
            x[c] = *value;
        }
        if (!rows.empty() && !(x[0] > rows.back().t)) fail(where + "t must increase");
        rows.push_back({x[0], {{x[1], x[2], x[3]}, {x[4], x[5], x[6]}, {x[7], x[8], x[9]}}, x[10]});
    }
    return rows;
}

void append_number(std::string& out, const char* format, double x) {
    std::array<char, 400> text;  // enough for any double in %.6f
    out.append(text.data(), static_cast<std::size_t>(
                                std::snprintf(text.data(), text.size(), format, x)));
}

std::string render(natu::SwayModel& model, const std::vector<Row>& rows) {
    std::string text = "t";
    for (std::size_t p = 0; p < natu::POINT_COUNT; ++p)
        for (const char* axis : {"_x_mm", "_y_mm", "_z_mm"})
            text += std::string(",") + natu::name(static_cast<natu::Point>(p)) + axis;
    text += '\n';
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const std::string where = "row " + std::to_string(i + 1) + ": ";
        const double dt = i == 0 ? rows[1].t - rows[0].t : rows[i].t - rows[i - 1].t;
        natu::Points moved;
        try {
            moved = model.step(dt, rows[i].drive, rows[i].arm);
        } catch (const natu::Error& e) {
            fail(where + e.what());
        }
        append_number(text, "%.9g", rows[i].t);
        for (const natu::Vec3& p : moved.values) {
            for (double x : p) {
                if (!std::isfinite(x)) fail(where + "the result is not finite");
                append_number(text, ",%.6f", 1000.0 * x);
            }
        }
        text += '\n';
    }
    return text;
}

void write_all(const std::string& path, const std::string& text) {
    const bool to_stdout = path == "-";
    std::FILE* f = to_stdout ? stdout : std::fopen(path.c_str(), "wb");
    if (!f) fail("cannot open " + path + ": " + std::strerror(errno));
    errno = 0;
    bool ok = std::fwrite(text.data(), 1, text.size(), f) == text.size() && std::fflush(f) == 0;
    int error = errno;
    if (!to_stdout && std::fclose(f) != 0 && ok) {
        ok = false;
        error = errno;
    }
    if (ok) return;
    if (error == EPIPE) throw ClosedPipe{};
    fail("cannot write " + (to_stdout ? "standard output" : path) + ": " + std::strerror(error));
}

}  // namespace

int main(int argc, char** argv) {
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);  // the output has LF line ends on every system
    _setmode(_fileno(stdout), _O_BINARY);
#endif
#ifdef SIGPIPE
    std::signal(SIGPIPE, SIG_IGN);  // report a closed pipe as a write error instead
#endif
    try {
        const std::optional<Args> args = parse_args(argc, argv);
        if (!args) return 0;
        natu::SwayModel model(natu::volume_from_ml(args->volume), args->condition, args->adult,
                              args->options);
        // The output is opened last, so a failed run leaves an existing file alone.
        write_all(args->output, render(model, read_rows(args->input)));
        return 0;
    } catch (const ClosedPipe&) {
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "natucpp: %s\n", e.what());
        return 2;
    }
}
