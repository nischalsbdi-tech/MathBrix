// Partial fraction decomposition with exact rational arithmetic (GCC/Clang, C++17).
// Build: g++ -std=c++17 -O2 partfrac.cpp -o partfrac
// Run:   ./partfrac "(2x+3)/(x^2+x-2)"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
using std::string;
using std::vector;
using I = __int128;

[[noreturn]] void die(const string& m) { throw std::runtime_error(m); }
I mulI(I a, I b) { I r; if (__builtin_mul_overflow(a, b, &r)) die("Numbers too large."); return r; }
I addI(I a, I b) { I r; if (__builtin_add_overflow(a, b, &r)) die("Numbers too large."); return r; }
I absI(I a) { return a < 0 ? -a : a; }
I gcdI(I a, I b) { a = absI(a); b = absI(b); while (b) { I t = a % b; a = b; b = t; } return a; }
string str(I v) {
    bool neg = v < 0; v = absI(v); string s;
    do { s += char('0' + int(v % 10)); v /= 10; } while (v);
    if (neg) s += '-';
    std::reverse(s.begin(), s.end());
    return s;
}

// A fraction that is always kept in lowest terms.
class Rational {
    I n_, d_;
public:
    Rational(I n = 0, I d = 1) : n_(n), d_(d) {
        if (!d_) die("Division by zero.");
        if (d_ < 0) { n_ = -n_; d_ = -d_; }
        I g = gcdI(n_, d_); n_ /= g; d_ /= g;
    }
    I num() const { return n_; }
    I den() const { return d_; }
    bool isZero() const { return !n_; }
    Rational operator-() const { return {-n_, d_}; }
    Rational operator+(const Rational& o) const { return {addI(mulI(n_, o.d_), mulI(o.n_, d_)), mulI(d_, o.d_)}; }
    Rational operator-(const Rational& o) const { return *this + -o; }
    Rational operator*(const Rational& o) const { return {mulI(n_, o.n_), mulI(d_, o.d_)}; }
    Rational operator/(const Rational& o) const { return *this * Rational(o.d_, o.n_); }
    bool operator==(const Rational& o) const { return n_ == o.n_ && d_ == o.d_; }
};

// A polynomial in one variable; coefficients are stored lowest degree first.
class Polynomial {
    vector<Rational> c_;
    void trim() { while (!c_.empty() && c_.back().isZero()) c_.pop_back(); }
public:
    Polynomial() = default;
    Polynomial(vector<Rational> c) : c_(std::move(c)) { trim(); }
    static Polynomial monomial(size_t power, Rational coeff = 1) {
        vector<Rational> c(power + 1);
        c[power] = coeff;
        return {c};
    }
    size_t size() const { return c_.size(); }
    bool isZero() const { return c_.empty(); }
    Rational operator[](size_t i) const { return i < c_.size() ? c_[i] : Rational(); }
    Rational leading() const { return c_.empty() ? Rational() : c_.back(); }
    bool operator==(const Polynomial& o) const { return c_ == o.c_; }

    Polynomial operator+(const Polynomial& o) const {
        vector<Rational> r(std::max(size(), o.size()));
        for (size_t i = 0; i < r.size(); ++i) r[i] = (*this)[i] + o[i];
        return {r};
    }
    Polynomial operator*(const Rational& k) const {
        vector<Rational> r = c_;
        for (auto& x : r) x = x * k;
        return {r};
    }
    Polynomial operator-() const { return *this * Rational(-1); }
    Polynomial operator*(const Polynomial& o) const {
        if (isZero() || o.isZero()) return {};
        if (size() + o.size() > 26) die("Degree is too high.");
        vector<Rational> r(size() + o.size() - 1);
        for (size_t i = 0; i < size(); ++i)
            for (size_t j = 0; j < o.size(); ++j) r[i + j] = r[i + j] + c_[i] * o.c_[j];
        return {r};
    }
    // Returns {quotient, remainder}.
    std::pair<Polynomial, Polynomial> divide(const Polynomial& b) const {
        vector<Rational> r = c_, q(size() >= b.size() ? size() - b.size() + 1 : 0);
        for (int i = int(q.size()) - 1; i >= 0; --i) {
            q[i] = r[i + b.size() - 1] / b.leading();
            for (size_t j = 0; j < b.size(); ++j) r[i + j] = r[i + j] - q[i] * b[j];
        }
        return {Polynomial(q), Polynomial(r)};
    }
    // Smallest integer that clears every denominator.
    I commonDenominator() const {
        I l = 1;
        for (const auto& x : c_) l = mulI(l / gcdI(l, x.den()), x.den());
        return l;
    }
    // Coprime integer coefficients with a positive leading term.
    Polynomial primitive() const {
        Polynomial p = *this * Rational(commonDenominator());
        I g = 0;
        for (const auto& x : p.c_) g = gcdI(g, x.num());
        return p * Rational(1, p.leading().num() < 0 ? -g : g);
    }
    string toString(char v) const {
        string s;
        for (int i = int(size()) - 1; i >= 0; --i) {
            Rational c = c_[i];
            if (c.isZero()) continue;
            I a = absI(c.num());
            bool neg = c.num() < 0;
            s += s.empty() ? (neg ? "-" : "") : (neg ? " - " : " + ");
            if (a != 1 || c.den() != 1 || !i) s += str(a);
            if (c.den() != 1) s += "/" + str(c.den());
            if (i) { if (c.den() != 1) s += "*"; s += v; if (i > 1) s += "^" + std::to_string(i); }
        }
        return s.empty() ? "0" : s;
    }
};

// Parser: produces numerator and denominator polynomials.
struct RationalFunction { Polynomial n, d; };

class Parser {
    using Rat = RationalFunction;
    string s; size_t i = 0; char var = 0; int depth = 0;
public:
    explicit Parser(string input) : s(std::move(input)) {}
    char variable() const { return var ? var : 'x'; }
    Rat parse() {
        Rat r = expr();
        if (peek()) die("Invalid syntax or unmatched parentheses.");
        return r;
    }
private:
    char peek() { while (i < s.size() && std::isspace((unsigned char)s[i])) ++i; return i < s.size() ? s[i] : 0; }
    bool eat(char c) { if (peek() != c) return false; ++i; return true; }
    Rat expr() {
        Rat a = term();
        while (peek() == '+' || peek() == '-') {
            bool minus = s[i++] == '-';
            Rat b = term();
            a = {a.n * b.d + (minus ? -b.n : b.n) * a.d, a.d * b.d};
        }
        return a;
    }
    Rat term() {
        Rat a = unary();
        for (;;) {
            if (eat('*')) { Rat b = unary(); a = {a.n * b.n, a.d * b.d}; }
            else if (eat('/')) {
                Rat b = unary();
                if (b.n.isZero()) die("The denominator is zero.");
                a = {a.n * b.d, a.d * b.n};
            } else if (std::isalnum((unsigned char)peek()) || peek() == '(' || peek() == '.') {
                Rat b = power(); a = {a.n * b.n, a.d * b.d};  // implicit multiplication
            } else return a;
        }
    }
    Rat unary() {
        if (eat('-')) { Rat a = unary(); return {-a.n, a.d}; }
        if (eat('+')) return unary();
        return power();
    }
    Rat power() {
        Rat a = atom();
        if (!eat('^')) return a;
        Rat e = unary();
        if (e.n.size() > 1 || e.d.size() > 1) die("Exponents must be whole numbers.");
        Rational k = e.n[0] / e.d[0];
        if (k.den() != 1 || absI(k.num()) > 12) die("Exponents must be integers from -12 to 12.");
        if (k.num() < 0) { if (a.n.isZero()) die("Division by zero."); std::swap(a.n, a.d); }
        Rat r{{{1}}, {{1}}};
        for (int j = 0; j < int(absI(k.num())); ++j) r = {r.n * a.n, r.d * a.d};
        return r;
    }
    Rat atom() {
        char c = peek();
        if (eat('(')) {
            if (++depth > 100) die("Too many nested parentheses.");
            Rat a = expr();
            if (!eat(')')) die("Unmatched parentheses.");
            --depth;
            return a;
        }
        if (std::isalpha((unsigned char)c)) {
            if (var && var != c) die("Use one variable only.");
            var = c; ++i;
            return {Polynomial::monomial(1), Polynomial::monomial(0)};
        }
        I num = 0, den = 1; bool dot = false, digit = false;
        while (i < s.size() && (std::isdigit((unsigned char)s[i]) || (s[i] == '.' && !dot))) {
            if (s[i] == '.') dot = true;
            else { num = addI(mulI(num, 10), s[i] - '0'); if (dot) den = mulI(den, 10); digit = true; }
            ++i;
        }
        if (!digit) die("Invalid syntax.");
        return {Polynomial({Rational(num, den)}), Polynomial::monomial(0)};
    }
};

// Splits a denominator into irreducible factors with multiplicities.
struct Factor { Polynomial f; int multiplicity; };

class Factoriser {
    Polynomial rest_;
    vector<Factor> factors_;

    static vector<I> divisors(I n) {
        n = absI(n);
        if (n > I(1000000000000LL)) die("Coefficients are too large to factor.");
        vector<I> d;
        for (I i = 1; i * i <= n; ++i)
            if (n % i == 0) { d.push_back(i); d.push_back(n / i); }
        return d;
    }
    bool take(const Polynomial& f) {
        auto [q, r] = rest_.divide(f);
        if (!r.isZero()) return false;
        rest_ = q;
        for (auto& x : factors_)
            if (x.f == f) { ++x.multiplicity; return true; }
        factors_.push_back({f, 1});
        return true;
    }
    bool takeLinear() {
        for (I a : divisors(rest_.leading().num()))
            for (I b : divisors(rest_[0].num()))
                for (int sign : {1, -1})
                    if (gcdI(a, b) == 1 && take({{sign * b, a}})) return true;
        return false;
    }
    void takeQuadratics() {
        for (int a = 1; a <= 4; ++a)
            for (int b = -20; b <= 20; ++b)
                for (int c = -20; c <= 20; ++c) {
                    int disc = b * b - 4 * a * c;
                    int root = disc < 0 ? 0 : int(std::lround(std::sqrt(double(disc))));
                    if (c && (disc < 0 || root * root != disc))
                        while (rest_.size() > 3 && take({{c, b, a}})) {}
                }
    }
public:
    explicit Factoriser(const Polynomial& p) : rest_(p.primitive()) {}
    vector<Factor> run() {
        while (rest_.size() > 1 && rest_[0].isZero()) take(Polynomial::monomial(1));
        while (rest_.size() > 1 && takeLinear()) {}
        takeQuadratics();
        if (rest_.size() > 1) take(rest_.primitive());
        return factors_;
    }
};

// One fraction: numerator / factor^power.
class Term {
    Polynomial num_, factor_;
    int power_;
public:
    Term(Polynomial num, Polynomial factor, int power) : num_(std::move(num)), factor_(std::move(factor)), power_(power) {}
    bool isNegative() const { return num_.leading().num() < 0; }
    // The term without its sign.
    string toString(char v) const {
        Polynomial n = isNegative() ? -num_ : num_;
        I l = n.commonDenominator();
        string top = (n * Rational(l)).toString(v), bot = factor_.toString(v);
        if (factor_.size() != 2 || !factor_[0].isZero()) bot = "(" + bot + ")";
        if (top.find(' ') != string::npos) top = "(" + top + ")";
        if (power_ > 1) bot += "^" + std::to_string(power_);
        if (l != 1) bot = "(" + str(l) + "*" + bot + ")";
        return top + "/" + bot;
    }
};

class Decomposition {
    Polynomial whole_;
    vector<Term> terms_;

    // Gauss-Jordan elimination on an augmented matrix.
    static vector<Rational> solve(vector<vector<Rational>> m) {
        size_t size = m.size();
        for (size_t c = 0; c < size; ++c) {
            size_t p = c;
            while (p < size && m[p][c].isZero()) ++p;
            if (p == size) die("Could not solve the system.");
            std::swap(m[c], m[p]);
            Rational pivot = m[c][c];
            for (auto& x : m[c]) x = x / pivot;
            for (size_t r = 0; r < size; ++r) {
                if (r == c || m[r][c].isZero()) continue;
                Rational k = m[r][c];
                for (size_t j = 0; j <= size; ++j) m[r][j] = m[r][j] - k * m[c][j];
            }
        }
        vector<Rational> x;
        for (const auto& row : m) x.push_back(row.back());
        return x;
    }
public:
    Decomposition(const Polynomial& n, const Polynomial& d) {
        auto [whole, remainder] = n.divide(d);
        whole_ = whole;
        if (d.size() < 2) return;
        size_t size = d.size() - 1;
        vector<Factor> factors = Factoriser(d).run();
        vector<Polynomial> cols;
        for (const auto& [f, m] : factors) {
            Polynomial pw = Polynomial::monomial(0);
            for (int k = 1; k <= m; ++k) {
                pw = pw * f;
                Polynomial cofactor = d.divide(pw).first;
                for (size_t j = 0; j + 1 < f.size(); ++j) cols.push_back(cofactor * Polynomial::monomial(j));
            }
        }
        vector<vector<Rational>> matrix(size, vector<Rational>(size + 1));
        for (size_t r = 0; r < size; ++r) {
            for (size_t c = 0; c < size; ++c) matrix[r][c] = cols[c][r];
            matrix[r][size] = remainder[r];
        }
        vector<Rational> x = solve(matrix);
        size_t i = 0;
        for (const auto& [f, m] : factors)
            for (int k = 1; k <= m; ++k) {
                vector<Rational> num;
                for (size_t j = 0; j + 1 < f.size(); ++j) num.push_back(x[i++]);
                Polynomial p(num);
                if (!p.isZero()) terms_.emplace_back(p, f, k);
            }
    }
    string toString(char v) const {
        string s = whole_.isZero() ? "" : whole_.toString(v);
        for (const auto& t : terms_) {
            s += s.empty() ? (t.isNegative() ? "-" : "") : (t.isNegative() ? " - " : " + ");
            s += t.toString(v);
        }
        return s.empty() ? "0" : s;
    }
};

// Public interface of the engine.
class PartialFractionEngine {
public:
    string decompose(const string& input) const {
        Parser parser(input);
        RationalFunction r = parser.parse();
        return Decomposition(r.n, r.d).toString(parser.variable());
    }
};

int main(int argc, char** argv) {
    const PartialFractionEngine engine;
    string line;
    auto run = [&engine](const string& e) {
        try { std::cout << engine.decompose(e) << '\n'; return 0; }
        catch (const std::exception& ex) { std::cerr << "Error: " << ex.what() << '\n'; return 1; }
    };
    if (argc > 1) return run(argv[1]);
    while (std::getline(std::cin, line)) if (!line.empty()) run(line);
}
