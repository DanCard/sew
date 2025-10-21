#ifndef VECTOR_H
#define VECTOR_H

#include <array>
#include <cmath>
#include <iostream>
#include <sstream>
#include <iomanip>

// Define Vec3 as a 3D double array
using Vec3 = std::array<double, 3>;

// Helper functions for working with volatile double[3] arrays
// These allow us to use volatile for thread-safe field access while still
// using Vec3 for calculations

// Load from volatile array to Vec3
inline Vec3 vload(const volatile double src[3])
{
    return {src[0], src[1], src[2]};
}

// Store from Vec3 to volatile array
inline void vstore(volatile double dest[3], const Vec3 &src)
{
    dest[0] = src[0];
    dest[1] = src[1];
    dest[2] = src[2];
}

// Set volatile array to zero
inline void vset_zero(volatile double dest[3])
{
    dest[0] = 0.0;
    dest[1] = 0.0;
    dest[2] = 0.0;
}

// Compound assignment: volatile += Vec3
inline void vadd_eq(volatile double dest[3], const Vec3 &src)
{
    dest[0] += src[0];
    dest[1] += src[1];
    dest[2] += src[2];
}

// Compound assignment: volatile -= Vec3
inline void vsub_eq(volatile double dest[3], const Vec3 &src)
{
    dest[0] -= src[0];
    dest[1] -= src[1];
    dest[2] -= src[2];
}

// Multiply volatile array by scalar in-place
inline void vmul_eq(volatile double dest[3], double scalar)
{
    dest[0] *= scalar;
    dest[1] *= scalar;
    dest[2] *= scalar;
}

// Overload operators for vector arithmetic

inline Vec3 operator+(const Vec3 &a, const Vec3 &b)
{
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

inline Vec3 &operator+=(Vec3 &a, const Vec3 &b)
{
    a[0] += b[0];
    a[1] += b[1];
    a[2] += b[2];
    return a;
}

inline Vec3 &operator-=(Vec3 &a, const Vec3 &b)
{
    a[0] -= b[0];
    a[1] -= b[1];
    a[2] -= b[2];
    return a;
}

inline Vec3 operator-(const Vec3 &a, const Vec3 &b)
{
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

inline Vec3 operator*(const Vec3 &a, double s)
{
    return {a[0] * s, a[1] * s, a[2] * s};
}

inline Vec3 operator*(double s, const Vec3 &a)
{
    return a * s;
}

inline Vec3 operator/(const Vec3 &a, double s)
{
    return {a[0] / s, a[1] / s, a[2] / s};
}

inline double dot(const Vec3 &a, const Vec3 &b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline Vec3 cross(const Vec3 &a, const Vec3 &b)
{
    return {a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]};
}

inline double magnitude_sq(const Vec3 &v)
{
    return v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
}

inline double magnitude(const Vec3 &v)
{
    return std::sqrt(magnitude_sq(v));
}

inline Vec3 normalize(const Vec3 &v) // Produce a unit vector.
{
    return v / magnitude(v);
}

// Helper function to format a double with a single-digit exponent.
inline std::string format_compact_scientific(double val)
{
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(0) << val;
    std::string str = oss.str();
    size_t e_pos = str.find('e');
    if (e_pos != std::string::npos && e_pos + 2 < str.length())
    {
        if (str[e_pos + 2] == '0')
        {
            str.erase(e_pos + 2, 1);
        }
    }
    return str;
}

inline int vec_format_flag_index()
{
    static const int index = std::ios_base::xalloc();
    return index;
}

inline int vec_width_flag_index()
{
    static const int index = std::ios_base::xalloc();
    return index;
}

inline std::ostream &enable_compact_vec_format(std::ostream &os)
{
    os.iword(vec_format_flag_index()) = 1;
    return os;
}

inline std::ostream &enable_plain_vec_format(std::ostream &os)
{
    os.iword(vec_format_flag_index()) = -1;
    return os;
}

struct VecFieldWidthSetter
{
    explicit VecFieldWidthSetter(std::streamsize width) : value(width) {}
    std::streamsize value;
};

inline VecFieldWidthSetter set_vec_field_width(std::streamsize width)
{
    return VecFieldWidthSetter(width);
}

inline std::ostream &operator<<(std::ostream &os, VecFieldWidthSetter setter)
{
    os.iword(vec_width_flag_index()) = static_cast<long>(setter.value);
    return os;
}

inline std::ostream &reset_vec_field_width(std::ostream &os)
{
    os.iword(vec_width_flag_index()) = 0;
    return os;
}

constexpr bool DEFAULT_VEC_COMPACT_FORMAT = true;
constexpr std::streamsize DEFAULT_VEC_COMPACT_WIDTH = 6;

inline std::ostream &operator<<(std::ostream &os, const Vec3 &v)
{
    long flag = os.iword(vec_format_flag_index());
    bool use_compact = (flag == 0) ? DEFAULT_VEC_COMPACT_FORMAT : (flag > 0);
    long width_flag = os.iword(vec_width_flag_index());
    std::streamsize width_override = width_flag > 0 ? static_cast<std::streamsize>(width_flag) : 0;
    std::streamsize width = width_override > 0 ? width_override : DEFAULT_VEC_COMPACT_WIDTH;

    os << std::setprecision(0) << std::scientific;
    if (use_compact)
    {
        os << std::setw(width) << format_compact_scientific(v[0])
           << std::setw(width) << format_compact_scientific(v[1])
           << std::setw(width) << format_compact_scientific(v[2]);
    }
    else
    {
        width += 1;
        os << std::setw(width) << v[0]
           << std::setw(width) << v[1]
           << std::setw(width) << v[2];
    }
    return os;
}

#endif // VECTOR_H
