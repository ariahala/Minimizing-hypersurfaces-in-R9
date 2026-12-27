// Verification for the six-pole estimate in construction.md.
// Read the integers in construction_coeffs.txt on standard input.
// Requires IEC 60559 binary64 arithmetic, round-to-nearest and no
// reassociation or multiply-add contraction. Compile as C++17.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <cstdio>
#include <limits>

#ifdef __FAST_MATH__
#error Disable fast-math
#endif

using std::array;
using std::abs;
using std::min;
using std::max;
using std::isfinite;
constexpr int dim = 3;
constexpr int terms = dim + dim*(dim+1)/2;
constexpr double inf = std::numeric_limits<double>::infinity();
constexpr double up = 1.000000000001;
constexpr double pad = 1e-240;
static_assert(std::numeric_limits<double>::is_iec559);
static_assert(std::numeric_limits<double>::digits == 53);
static_assert(std::numeric_limits<double>::max_exponent == 1024);
static_assert(FLT_EVAL_METHOD == 0);
static_assert(std::numeric_limits<double>::has_denorm == std::denorm_present);

template<class T> T sq(const T& x) { return x*x; }

// Enclosure on the cube of signed unit coordinates.
// Center, linear terms, lower triangular quadratic terms and uniform error.
struct P {
    double c, a[terms], d;

    P(double x = 0) : c(x), a{}, d(4e-16*abs(x) + pad) {}
    P(double x, double radius, int j) : c(x), a{}, d(0) { a[j] = radius; }

    double lin() const {
        double v = 0;
        for (int i=0; i<dim; ++i) v += abs(a[i]);
        return v;
    }
    double quad() const {
        double v = 0;
        for (int i=dim; i<terms; ++i) v += abs(a[i]);
        return v;
    }
    double radius() const { return (lin()+quad()+d)*up + pad; }
    double mag() const { return (abs(c)+radius())*up + pad; }
    double precision() const { return 4e-15*mag() + pad; }
    bool positive() const { return mag() < 1e60 && c > radius(); }

    P operator-() const {
        P z = *this;
        z.c = -c;
        for (int i=0; i<terms; ++i) z.a[i] = -a[i];
        return z;
    }
    friend P operator+(const P& x, const P& y) {
        P z;
        z.c = x.c + y.c;
        for (int i=0; i<terms; ++i) z.a[i] = x.a[i] + y.a[i];
        z.d = (x.d + y.d + z.precision())*up;
        return z;
    }
    friend P operator-(const P& x, const P& y) { return x + (-y); }

    friend P operator*(const P& x, const P& y) {
        P z;
        z.c = x.c*y.c;
        for (int i=0; i<dim; ++i) z.a[i] = x.a[i]*y.c + x.c*y.a[i];
        int k=dim;
        for (int i=0; i<dim; ++i) for (int j=0; j<=i; ++j,++k) {
            double v = x.c*y.a[k] + x.a[k]*y.c + x.a[i]*y.a[j];
            if (i!=j) v += x.a[j]*y.a[i];
            z.a[k] = v;
        }
        double l=x.lin(), q=x.quad(), m=y.lin(), r=y.quad();
        double X=abs(x.c)+l+q+x.d, Y=abs(y.c)+m+r+y.d;
        z.d = (x.d*Y+y.d*X+l*r+q*(m+r)+4e-15*X*Y)*up + pad;
        if (!(X < 1e60 && Y < 1e60)) z.d = inf;
        return z;
    }
    friend P operator*(const P& x, double y) {
        P z;
        z.c = x.c*y;
        for (int i=0; i<terms; ++i) z.a[i] = x.a[i]*y;
        z.d = (x.d*abs(y) + z.precision())*up;
        return z;
    }
    friend P operator*(double y, const P& x) { return x*y; }

    friend P operator/(const P& x, const P& y) {
        // Any finite proposed quotient is permitted. Bound its residual.
        P z;
        double lower = abs(y.c)-y.radius();
        if (!(lower>1e-60 && y.mag()<1e60)) {
            z.d = inf;
            return z;
        }
        z.c = x.c/y.c;
        for (int i=0; i<dim; ++i) z.a[i] = (x.a[i]-y.a[i]*z.c)/y.c;
        int k=dim;
        for (int i=0; i<dim; ++i) for (int j=0; j<=i; ++j,++k) {
            double v = x.a[k]-y.a[k]*z.c-y.a[i]*z.a[j];
            if (i!=j) v -= y.a[j]*z.a[i];
            z.a[k] = v/y.c;
        }
        z.d = (x-z*y).mag()/lower*up + pad;
        return z;
    }

    bool lower_positive() const {
        // Minimize each diagonal quadratic with its linear term.
        double r=d;
        int k=dim;
        for (int i=0; i<dim; ++i) for (int j=0; j<=i; ++j,++k) {
            if (i!=j) {
                r += abs(a[k]);
                continue;
            }
            double b=abs(a[i]), t=a[k];
            if (t>0 && b<=2*t) r += (b/t)*b*.25;
            else r += b-t;
        }
        return mag() < 1e60 && c > r*up+pad;
    }
    bool lower_polynomial() {
        // Choose an exact polynomial minorant for the free multiplier.
        if (!(mag() < 1e60)) return false;
        c = std::nextafter(c-d, -inf);
        d = 0;
        return isfinite(c);
    }
};

constexpr int K=5, L=2, N=6, M=4, MH=4;
constexpr int NC=2+4*(N+L*M)+M*(K*2-L)+2*MH;
static array<P,NC> coeff;

// Reciprocal of a lower bound for the even pole kernel.
static P inverse_kernel(P z) {
    P v=1-z, r=4*v;
    P f=1+z*(3.5+z*(-35./24+z*(.4375-z*.044)));
    P A=1+r*(28+r*(70+r*(28+r)));
    P B=16*(1+r*(7+r*(7+r)));
    return sq(sq(v))*A/(f*B)+0x1p-18;
}

struct Radial {
    P R,D,w,wt,g,j,dg,dj;
    P f[4], df[4], fa[K][4], dfa[K][4], ft[K], dft[K], target;
    explicit Radial(P R) : R(R), D(1-R) {
        w = 1/(1+4*R);
        P a=1-w, p=w*w, dp=-8*w*p, profile[N], derivative[N];
        wt = coeff[0]*p;
        target = coeff[NC-1];
        for (int i=0; i<N; ++i) {
            profile[i]=p;
            derivative[i]=dp;
            dp=dp*a+p*(4*w*w);
            p=p*a;
        }
        auto calc=[&](int start,int n,int stride,P& val,P& der) {
            val=der=0;
            for (int i=0; i<n; ++i) {
                val=val+coeff[start+i*stride]*profile[i];
                der=der+coeff[start+i*stride]*derivative[i];
            }
        };
        for (int d=0; d<4; ++d) calc(1+d,N,4,f[d],df[d]);
        int idx=1+4*(N+L*M);
        for (int i=0; i<K; ++i) {
            if (i<L) {
                for (int d=0; d<4; ++d) calc(1+4*(N+i*M)+d,M,4,fa[i][d],dfa[i][d]);
                calc(idx,M,1,ft[i],dft[i]);
                idx+=M;
            } else {
                calc(idx,M,2,fa[i][0],dfa[i][0]);
                for (int d=1; d<4; ++d) fa[i][d]=dfa[i][d]=0;
                calc(idx+1,M,2,ft[i],dft[i]);
                idx+=2*M;
            }
        }
        calc(idx,MH,1,g,dg);
        calc(idx+MH,MH,1,j,dj);
        assert(idx+2*MH==NC-1);
    }

    bool curvature_positive() const {
        // All vertices of the normal simplex, and both endpoints of each
        // Rayleigh quotient interval used to bound the curvature penalty.
        for (int i=0; i<3; ++i) {
            P u=(i==1), t=(i==2);
            P h=wt-g*(R*u+t)+j*(R*D*u), a=R*D*(1-u);
            for (int q=0; q<2; ++q) for (int z=0; z<2; ++z)
                if (!(h+q*g-z*j*a).lower_positive()) return false;
        }
        return true;
    }
};

struct Angular {
    P x[3], mu[3], Te[3], G0[3], G1[3], G2[3];
    P f[4], df[4], h0, h1;
    Angular(const Radial& r, P s, P z) {
        x[0]=1-s;
        x[1]=s*(1-z);
        x[2]=s*z;
        for (int i=0; i<3; ++i) mu[i]=inverse_kernel(r.D*x[i]);
        P p[3]={x[0],x[1],x[2]};
        for (int d=0; d<4; ++d) {
            f[d]=r.f[d];
            df[d]=r.df[d];
        }
        for (int i=0; i<K; ++i) {
            int a=4+2*i;
            P sum=p[0]+p[1]+p[2];
            P X=p[0]*x[0]+p[1]*x[1]+p[2]*x[2], Y=X-3./(a+1);
            for (int d=0; d<4; ++d) {
                f[d]=f[d]+Y*r.fa[i][d];
                df[d]=df[d]+Y*r.dfa[i][d];
            }
            P v=a*r.ft[i];
            h0=h0+v*((a-1)*sum-(a+1)*X);
            h1=h1+v*X;
            P g0=(-a*.5)*(r.fa[i][0]+r.fa[i][3]+2*r.D*r.dft[i]);
            P g1=(-a*.5)*(r.fa[i][1]-r.fa[i][3]);
            P g2=(-a*.5)*r.fa[i][2];
            for (int d=0; d<3; ++d) {
                Te[d]=Te[d]+p[d]*(a-1)*v;
                G0[d]=G0[d]+g0*p[d];
                G1[d]=G1[d]+g1*p[d];
                G2[d]=G2[d]+g2*p[d];
                p[d]=p[d]*x[d];
            }
        }
    }
};

// Store Bernstein coefficients multiplied by both binomial factors.
// Products are then ordinary convolution. Both degrees are the same.
constexpr int choose(int d,int j) {
    return j==0||j==d ? 1 : choose(d-1,j-1)+choose(d-1,j);
}

template<int d> struct Grid {
    P c[d+1][d+1];

    Grid() = default;
    Grid(P x) {
        for (int i=0; i<=d; ++i) for (int j=0; j<=d; ++j)
            c[i][j]=x*double(choose(d,i)*choose(d,j));
    }
    // Values at the origin, at the pure tangential normal and at the
    // pure longitudinal normal, in this order.
    Grid(P a,P b,P f) {
        static_assert(d==1);
        c[0][0]=c[0][1]=a;
        c[1][0]=b;
        c[1][1]=f;
    }
    friend Grid operator+(const Grid& a,const Grid& b) {
        Grid z;
        for (int i=0; i<=d; ++i) for (int j=0; j<=d; ++j)
            z.c[i][j]=a.c[i][j]+b.c[i][j];
        return z;
    }
    friend Grid operator-(const Grid& a,const Grid& b) {
        Grid z;
        for (int i=0; i<=d; ++i) for (int j=0; j<=d; ++j)
            z.c[i][j]=a.c[i][j]-b.c[i][j];
        return z;
    }
    friend Grid operator*(const Grid& a,const P& b) {
        Grid z;
        for (int i=0; i<=d; ++i) for (int j=0; j<=d; ++j)
            z.c[i][j]=a.c[i][j]*b;
        return z;
    }
    friend Grid operator*(const P& a,const Grid& b) { return b*a; }

    template<int e> Grid<d+e> operator*(const Grid<e>& b) const {
        Grid<d+e> z;
        for (int i=0; i<=d; ++i) for (int j=0; j<=d; ++j)
            for (int k=0; k<=e; ++k) for (int l=0; l<=e; ++l)
                z.c[i+k][j+l]=z.c[i+k][j+l]+c[i][j]*b.c[k][l];
        return z;
    }
    template<int e> Grid<e> elevate() const {
        static_assert(e>=d);
        if constexpr(e==d) return *this;
        else return (*this)*Grid<e-d>(P(1));
    }
};

using G=Grid<1>;
constexpr int degree=6;
struct Co {
    P p,q,y[3];
    friend Co avg(const Co& a,const Co& b) {
        Co r;
        r.p=(a.p+b.p)*.5;
        r.q=(a.q+b.q)*.5;
        for (int i=0; i<3; ++i) r.y[i]=(a.y[i]+b.y[i])*.5;
        return r;
    }
};
using Row=array<Co,degree+1>;
using Square=array<Row,degree+1>;

static Square make(const Radial& r,const Angular& w) {
    P R=r.R, V=r.D, g=r.g, j=r.j, eta=R+0x1p-20;
    G one(P(1)), u(0,0,1), t(0,1,0), l(1,0,0), rho(0,1,1);
    G E=t+R*u, C=R*u, b2=V*C, k=E-R, a=(R*V)*(one-u);
    auto d=E*(one-E)-b2.elevate<2>();
    G h=r.wt-g*E+j*b2;

    const P *f=w.f, *df=w.df;
    G a0=f[0]+f[1]*E+f[2]*b2, da0=df[0]+df[1]*E+df[2]*b2;
    P x=f[3], m=x-2*f[1]+2*r.dg, n=f[2]+r.dj;
    auto div=(5-8*R+E)*a0+(2*(f[2]+df[3]))*(b2*k)+x*(d-7*b2.elevate<2>())
             +2*(a*da0)+(w.h0+w.h1*t).elevate<2>();
    auto core=Grid<2>(-r.target)-div-r.wt*(P(9)+64*sq(r.w)*a).elevate<2>()
              +j*(d-7*b2.elevate<2>())+2*r.dj*(b2*k);

    G d3=h+g, tau=2*h+g*(one-k)-j*a;
    auto delta=h*(tau-h)+(g*R*(g-j*V))*l.elevate<2>();
    auto Z=2*(delta*d3)+h*(tau*d3+delta);
    G chi=m*k+(2*n)*a-x*(one-k);
    auto sig=l*((R*x*(x+m-2*V*n))*u-(sq(m)*.25)*t);
    auto gam=h*chi+(R*(g*(2*V*n-m-2*x)+j*x*V))*l.elevate<2>();
    auto num=Z*(u*(chi*chi)-4*sig.elevate<3>())
             +u*((2*d3+h)*(gam*gam)+sq(x)*(tau*(2*delta+h*tau)).elevate<5>()
                 +2*x*(tau*h*gam).elevate<5>());

    G Ng[3];
    for (int i=0; i<3; ++i) {
        G W=w.G0[i]+w.G1[i]*E+w.G2[i]*b2;
        Ng[i]=W-w.Te[i];
        core=core+w.x[i]*(C*(w.Te[i]-2*W));
    }
    auto Q=tau*Z;
    auto W=(eta*rho)*Q;
    auto A=Q*(eta*core+h*(4*l+2*V*u))-(eta*R*V*.25)*num
           +(2*eta*V)*(u*h*tau*(d3*gam-x*delta.elevate<3>()))
           +(4*V)*(u*h*tau*delta*d3);
    auto B=W.elevate<degree>();
    auto G0=W*Ng[0], G1=W*Ng[1], G2=W*Ng[2];

    Square y;
    for (int i=0; i<=degree; ++i) for (int j=0; j<=degree; ++j) {
        double v=1./(choose(degree,i)*choose(degree,j));
        y[i][j]={A.c[i][j]*v, B.c[i][j]*v, {G0.c[i][j]*v,G1.c[i][j]*v,G2.c[i][j]*v}};
    }
    return y;
}

struct Frame {
    P R,x[3],m[3],b[3],t[3];
    Co endpoint;

    explicit Frame(const Radial& r,const Angular& w) : R(r.R) {
        for (int i=0; i<3; ++i) {
            x[i]=w.x[i];
            m[i]=w.mu[i];
            b[i]=1+m[i]*w.Te[i];
            t[i]=x[i]*m[i];
        }
        // At the far radial endpoint the first column factors through eta.
        // Compute the quotient directly to avoid division near the origin.
        P a=R*r.D, h=r.wt-r.g, tau=2*h+r.g*R-r.j*a;
        P delta=h*(tau-h), Z=2*delta*r.wt+h*(tau*r.wt+delta);
        endpoint.q=tau*Z;
        endpoint.p=endpoint.q*(-r.target-(6-8*R)*(w.f[0]+w.f[1])
                    -2*a*(w.df[0]+w.df[1])-w.h0-w.h1-r.wt*(9+64*a*sq(r.w)));
        for (int i=0; i<3; ++i)
            endpoint.y[i]=endpoint.q*(w.G0[i]+w.G1[i]-w.Te[i]);
    }

    bool check(const Row& row,bool last) const {
        P L=0;
        for (int i=0; i<=degree; ++i) {
            const auto& v=(last&&i==0) ? endpoint : row[i];
            P alpha=v.p+L*(double(i)/degree);
            P a[3];
            for (int k=0; k<3; ++k) a[k]=alpha*m[k]+v.q*b[k];

            // The determinant and trace on the orthogonal two-plane,
            // and the numerator of the constrained quadratic minimum,
            // with all three reciprocals of the kernel multiplied in.
            P den=0, num=0, tr=0;
            for (int j=0; j<3; ++j) {
                int k=(j+1)%3, l=(j+2)%3;
                den=den+t[j]*a[k]*a[l];
                tr=tr+(1-x[j])*a[j]*m[k]*m[l];
                num=num+x[j]*a[l]*((v.q*b[j]+2*m[j]*v.y[j])*a[k]
                                    -m[j]*t[k]*sq(v.y[j]-v.y[k]));
            }
            if (!(den.positive() && tr.lower_positive())) return false;
            P margin=v.p+R*(num/den);
            if (last&&i==0) margin=margin*(R+0x1p-20);
            if (i==degree) return margin.lower_positive();
            L=margin*(double(degree)/(degree-i));
            if (!L.lower_polynomial()) return false;
        }
        return false;
    }
};

// Bernstein subdivision in the radial normal variable.
static bool radial(const Frame& f,const Square& s,int level=0,bool last=true,bool first=true) {
    int err=-1;
    for (int i=0; i<=degree; ++i) {
        bool ok=first&&i==0 ? s[0][0].p.lower_positive() : f.check(s[i],last&&i==degree);
        if (!ok) {
            err=i;
            break;
        }
    }
    if (err<0) return true;
    if (level>=9 || err==0 || err==degree) return false;
    Square left, right, work=s;
    for (int k=0; k<=degree; ++k) {
        left[k]=work[0];
        right[degree-k]=work[degree-k];
        for (int i=0; i<degree-k; ++i) for (int j=0; j<=degree; ++j)
            work[i][j]=avg(work[i][j],work[i+1][j]);
    }
    return radial(f,left,level+1,false,first) && radial(f,right,level+1,last,false);
}

struct Box {
    array<double,dim> mid,rad;
};

static bool evaluate(const Box& v) {
    P R(v.mid[0],v.rad[0],0), s(v.mid[1],v.rad[1],1), z(v.mid[2],v.rad[2],2);
    Radial r(R);
    if (!r.curvature_positive()) return false;
    Angular w(r,s,z);
    return radial(Frame(r,w),make(r,w));
}

static long long leaves=0;
static int maxdepth=0;

static bool visit(const Box& v,int depth) {
    if (depth>=12 && evaluate(v)) {
        ++leaves;
        maxdepth=max(maxdepth,depth);
        return true;
    }
    if (depth>=46) {
        std::fprintf(stderr,"Unverified box at %.15g %.15g %.15g\n",
                     v.mid[0],v.mid[1],v.mid[2]);
        return false;
    }
    // This heuristic only selects the split direction.
    double scores[3]={
        8*v.rad[0]/(.45+v.mid[0]),
        4*v.rad[1]*(1+.1/(v.mid[0]+v.mid[1]+.03)
                    +.03/(v.mid[1]+.00001+sq(sq(v.mid[0])))),
        2*v.rad[2]*min(1.,.003+v.mid[1]*3)
    };
    int k=0;
    for (int j=1; j<dim; ++j) if (scores[j]>scores[k]) k=j;

    Box left=v, right=v;
    left.rad[k]=right.rad[k]=v.rad[k]*.5;
    left.mid[k]-=left.rad[k];
    right.mid[k]+=right.rad[k];
    return visit(left,depth+1) && visit(right,depth+1);
}

int main() {
    if (std::fegetround()!=FE_TONEAREST ||
        std::numeric_limits<double>::denorm_min()*2==0) return 2;

    for (int i=0; i<NC; ++i) {
        long long n;
        if (std::scanf("%lld",&n)!=1 || n < -200000000000LL || n > 200000000000LL)
            return 2;
        if (i==0 && n<=0) return 2;
        if (i==NC-1 && n!=54760000) return 2;
        coeff[i]=P(double(n)/1000000000.);
    }
    for (int i=0; i<16; ++i) {
        for (int j=0; j<8; ++j) for (int k=0; k<4; ++k) {
            Box b={{(i+.5)/16,(j+.5)*.6875/8,(k+.5)/8},{1./32,.6875/16,1./16}};
            if (!visit(b,9)) return 1;
        }
        std::printf("Slice %d of 16 complete\n",i+1);
        std::fflush(stdout);
    }
    std::printf("PASS %lld spatial leaves, maximum depth %d\n",leaves,maxdepth);
}
