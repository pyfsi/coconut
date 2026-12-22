'''
quotes.py: a quote or fact about coupled problems for every day (shown in the green header, chosen by the date)

Fluid-structure interaction, aeroelasticity, partitioned coupling and other coupled systems: well-attested quotes, facts
from history and the literature, and a few lines of our own. "Attributed" marks a quote whose source is uncertain.
'''
import datetime

QUOTES = [
    # ---------------- quotes ---------------- #
    "To every action there is always opposed an equal reaction. — Isaac Newton, Principia, 1687",
    "When we try to pick out anything by itself, we find it hitched to everything else in the Universe. "
    "— John Muir, 1911",
    "Everything is connected to everything else. — Barry Commoner, first law of ecology, 1971",
    "Only connect! — E. M. Forster, Howards End, 1910",
    "Whatever affects one directly, affects all indirectly. — Martin Luther King Jr., 1963",
    "More is different. — Philip W. Anderson, 1972",
    "No man is an island, entire of itself. — John Donne, 1624",
    "I bend, and do not break. — the reed to the oak, in La Fontaine's fable, 1668",
    "Nothing in the world is softer or weaker than water, yet nothing is better at overcoming the hard and strong. "
    "— Tao Te Ching, chapter 78",
    "Dripping water hollows out stone. — Ovid",
    "Be water, my friend. — Bruce Lee, 1971 (he did not say what the structure should be)",
    "Some fear flutter because they do not understand it, and some fear it because they do. — attributed to "
    "Theodore von Kármán",
    "The indirect procedure can be done while half asleep, or while thinking about other things. — Gauss on "
    "iterative solution, letter to Gerling, 1823",
    "An odd kind of sympathy. — Christiaan Huygens, 1665, on two pendulum clocks on one beam that always ended up "
    "swinging in opposite directions, in time",
    "If you want to go fast, go alone. If you want to go far, go together. — proverb (explicit and implicit coupling)",
    "Coming together is a beginning, staying together is progress, and working together is success. — often "
    "attributed to Henry Ford",
    "Everything flows. — Heraclitus, as later summarised (panta rhei)",
    "The mountains flowed before the Lord. — Song of Deborah, the origin of the Deborah number (Reiner, 1964)",
    "Essentially, all models are wrong, but some are useful. — George E. P. Box",
    "The purpose of computing is insight, not numbers. — Richard Hamming",
    "It is possible to fly without motors, but not without knowledge and skill. — Wilbur Wright",
    # ---------------- history: aeroelasticity and FSI in practice ---------------- #
    "The Tacoma Narrows Bridge failed on 7 November 1940 in a wind of about 64 km/h: torsional flutter, an "
    "aeroelastic instability, not a simple resonance.",
    "The first recorded flutter case: the tail of the Handley Page O/400 bomber, 1916. The cure was a torque tube "
    "that tied the two elevators together.",
    "Collar's triangle (1946): aerodynamic, elastic and inertial forces. Aerodynamic and elastic give static "
    "aeroelasticity, such as divergence; all three give flutter.",
    "Theodorsen's NACA Report 496 (1935) gave the unsteady lift on an oscillating airfoil, still the start of every "
    "flutter course.",
    "The Wright Flyer steered by warping its wings: aeroelastic control in 1903, decades before the word existed.",
    "The X-29 had forward-swept wings, which diverge easily; tailored composite skins kept them from twisting off.",
    "The Lockheed Electra lost two aircraft in 1959 and 1960 to whirl flutter: wing, engine mount and propeller "
    "coupled into a growing motion.",
    "NASA's Helios solar wing broke up in 2003 after large, unforeseen deformations. The report asked for "
    "multidisciplinary time-domain analysis: a coupled simulation.",
    "On the opening weekend of 2000, London's Millennium Bridge swayed under walkers who fell in step with it: "
    "people and structure as one coupled system.",
    "The pogo oscillation of rockets couples thrust, propellant lines and structure. On Apollo 13 it shut down the "
    "centre engine of the second stage early.",
    "Helicopter ground resonance couples the lead-lag motion of the blades with the body on its landing gear; it "
    "can destroy a helicopter in seconds.",
    "In 2012 tubes of the new San Onofre steam generators wore through by fluid-elastic instability; the plant "
    "never restarted.",
    "Water hammer: Joukowsky (1898) found the pressure jump rho c dv; the elastic pipe wall lowers the wave speed c "
    "(Korteweg, 1878). A coupled problem from the start.",
    "The Boeing 787 wing bent about 7.6 m upward in its ultimate load test in 2010. Flexibility is a design choice.",
    "The Pazy wing of the Technion bends by up to half its span in the wind tunnel: a benchmark for large "
    "aeroelastic deformations.",
    "Aeolian tones: Strouhal (1878) found that a wire in the wind sings at a frequency proportional to U/d; the "
    "Strouhal number of a cylinder is about 0.2.",
    "Vortex-induced vibration locks in when the shedding frequency meets a natural frequency of the structure: the "
    "structure then dictates the shedding.",
    # ---------------- numerics of coupled problems ---------------- #
    "The added-mass effect: when the fluid is about as dense as the structure, loose coupling becomes unstable, and "
    "a smaller time step makes it worse.",
    "Added mass: a sphere accelerating in an ideal fluid behaves as if it carried half the mass of the fluid it "
    "displaces.",
    "A wine glass rings lower when it holds wine: the fluid adds mass to the vibrating structure.",
    "Air is about a thousand times less dense than the material of a wing: loose coupling often works. Blood is "
    "about as dense as an artery wall: that needs strong coupling.",
    "Aitken's delta-squared process dates from 1926; in FSI it became dynamic relaxation (Küttler and Wall, 2008).",
    "Gauss described the iterative method in 1823, Seidel published it in 1874; every partitioned coupling iteration "
    "is its descendant.",
    "Banach (1922): a contraction has exactly one fixed point, and iterating finds it. Coupling iterations hope for "
    "the same.",
    "Broyden (1965): update an approximate Jacobian from the steps you took. Quasi-Newton coupling learns the same way.",
    "IQN-ILS (Degroote, Bathe and Vierendeels, 2009) builds the inverse Jacobian of the coupled problem from earlier "
    "iterations, without derivatives of either solver.",
    "A quasi-Newton coupling method remembers its past attempts and takes a better step. A fine rule for people too.",
    "The residual of a coupling iteration: r = x~ - x, the displacement after one pass through both solvers minus "
    "the one that went in.",
    "Partitioned: each solver does what it does best, and the coupling makes them agree.",
    "Monolithic comes from the Greek for 'single stone'. Partitioned solvers prefer good mortar.",
    "Interface quantities: displacements from the structure to the fluid, pressure and traction back. Equal and "
    "opposite, as Newton said.",
    "Map the loads with the transpose of the displacement mapping, and the work done at the interface is the same "
    "on both sides.",
    "Radial basis functions map data between meshes that do not match, without needing a connectivity.",
    "Geometric conservation law: a moving mesh must not create mass out of the motion itself (Thomas and Lombard, "
    "1979).",
    "Arbitrary Lagrangian-Eulerian: the mesh moves as it likes, the fluid as it must.",
    "A good predictor saves coupling iterations: extrapolate the interface from the previous time steps.",
    "The immersed boundary method was made by Charles Peskin in the 1970s for the flow through heart valves.",
    "Wet natural frequencies are lower than dry ones: a structure in water carries the water with it (Lamb, 1920).",
    "Mesh smoothing moves the interior nodes so that the cells survive the motion of the boundary. Ask the negative "
    "cell volumes.",
    # ---------------- nature and everyday life ---------------- #
    "A dead trout can swim upstream in the vortex wake of a cylinder: it is pushed by the flow it rides "
    "(Beal et al., 2006).",
    "Palm trees bend in a hurricane. By reconfiguring, flexible structures let their drag grow slower than with the "
    "square of the speed.",
    "The dark spot near the tip of a dragonfly wing, the pterostigma, raises the speed at which the wing would "
    "flutter (Norberg, 1972).",
    "Your voice is fluid-structure interaction: air from the lungs sets the vocal folds into flow-induced vibration.",
    "Snoring is flutter of the soft palate in the breathing flow.",
    "A flag flaps above a critical wind speed: a slender structure, a flow, and a feedback between the two.",
    "Pulse wave velocity in an artery: c = sqrt(E h / (2 rho r)), the Moens-Korteweg equation. Stiffer arteries, "
    "faster pulse.",
    "Crosswind kites (Loyd, 1980): a kite that flies fast across the wind can harvest far more power than one that "
    "only pulls. The start of airborne wind energy.",
    # ---------------- other coupled systems ---------------- #
    "Couple electricity and magnetism and you get light. — after Maxwell, 1865",
    "Bjerknes (1969): ocean and atmosphere drive each other, and El Niño is their coupled oscillation.",
    "Manabe and Bryan coupled an ocean model to an atmosphere model in 1969; the first coupled climate model.",
    "Lotka and Volterra (1925, 1926): predators and prey, two equations, one coupled cycle.",
    "Tides slow the Earth and push the Moon away, about 3.8 cm a year: a coupled problem over billions of years.",
    "Two pendulums joined by a weak spring swap their energy back and forth. Weak coupling, strong consequences.",
    "The Wilberforce pendulum bobs up and down, then twists, then bobs again: two motions, one spring.",
    # ---------------- lines of our own ---------------- #
    "Fluid: 'I am under a lot of pressure.' Structure: 'I noticed. I moved.'",
    "It takes two to converge.",
    "Strong coupling: keep talking until you agree.",
    "One-way coupling: talking without listening. Fine, as long as the other side has nothing to say.",
    "A converged coupling iteration is just two solvers agreeing to disagree less than the tolerance.",
    "When the coupling diverges, try relaxing. It works for people as well.",
    "Interfaces are where the interesting things happen.",
    "The sky is not the limit; it is the playground. — an airborne wind energy motto of our own",
    "A kite is a wing on a string: an aeroelastic structure, a tether and a control system, all coupled.",
    "Every coconut falls by the same rules, but it takes two solvers to know where it lands.",
    "Small residuals, big confidence.",
    "Mesh with care, couple with patience.",
    "The best is yet to converge.",
]


def of_the_day(day=None):
    '''The quote of a day (default today), in a fixed order.'''
    day = day or datetime.date.today()
    return QUOTES[(day.toordinal()) % len(QUOTES)]
