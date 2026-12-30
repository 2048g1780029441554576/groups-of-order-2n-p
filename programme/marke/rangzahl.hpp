// Exakte Arithmetik für die in rang.cpp benutzten Operationen bis n=10.
// Bei zu großer Dimension oder Überlauf sofort abbrechen.
#pragma once
struct Z {
    __int128 x;
    Z(__int128 value = 0) : x(value) {}
    Z& operator+=(Z b) {
        if (__builtin_add_overflow(x, b.x, &x)) throw std::overflow_error("rang +");
        return *this;
    }
    friend Z operator*(Z a, Z b) {
        Z c;
        if (__builtin_mul_overflow(a.x, b.x, &c.x)) throw std::overflow_error("rang *");
        return c;
    }
    friend Z operator<<(Z a, int n) {
        if (n < 0 || n > 126) throw std::overflow_error("rang <<");
        return a * Z(__int128(1) << n);
    }
    friend bool operator!=(Z a, Z b) { return a.x != b.x; }
    friend bool operator>=(Z a, Z b) { return a.x >= b.x; }
    friend Z operator%(Z a, Z b) {
        if (b.x <= 0) throw std::domain_error("rang %");
        return a.x % b.x;
    }
    friend Z operator/(Z a, Z b) {
        if (a % b != 0) throw std::domain_error("rang /");
        return a.x / b.x;
    }
    friend std::ostream& operator<<(std::ostream& out, Z a) {
        __uint128_t v = a.x;
        if (a.x < 0) { out << '-'; v = -v; }
        std::string s;
        do { s += char('0' + v % 10); v /= 10; } while (v);
        return out << std::string(s.rbegin(), s.rend());
    }
};
