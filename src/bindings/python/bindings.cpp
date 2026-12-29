#include <pybind11/cast.h>
#include <pybind11/iostream.h>
#include <pybind11/pybind11.h>
#include <pybind11/pytypes.h>

#include "stabaal/simulator.hpp"
#include "stabaal/types.hpp"

namespace py = pybind11;

using InverseSim = stabaal::Simulator<>;

PYBIND11_MODULE(stabaal, m) {
    m.doc() = "Dynamic Stabilizer Circuit Simulation";

    constexpr auto constructor_doc =
        "Initialize all qubits to |0>. Purification compression levels are 0 (disabled, "
        "default), 1 (pairwise CX), and 2 (exact Gaussian elimination).";
    auto inverse =
        py::class_<InverseSim>(m, "InverseTableau",
                               "Stabilizer simulator using an inverse tableau backend.")
            .def(py::init<stabaal::QubitSize, int>(), py::arg("num_qubits"),
                 py::arg("compression_level") = 0, constructor_doc)
            .def("add", &InverseSim::Add, "Allocate a qubit initialized to |0> and return its id.")
            .def("num_qubits", &InverseSim::NumQubits, "Return the number of active qubits.")
            .def("discard", &InverseSim::Discard, py::arg("q"), "Discard qubit q.")
            .def("h", &InverseSim::H, py::arg("q"), "Apply a Hadamard gate to qubit q.")
            .def("s", &InverseSim::S, py::arg("q"), "Apply an S gate to qubit q.")
            .def("sdg", &InverseSim::Sdg, py::arg("q"), "Apply an S† gate to qubit q.")
            .def("sx", &InverseSim::Sx, py::arg("q"), "Apply an √X gate to qubit q.")
            .def("i", &InverseSim::I, py::arg("q"), "Apply the identity gate to qubit q.")
            .def("x", &InverseSim::X, py::arg("q"), "Apply a X gate to qubit q.")
            .def("z", &InverseSim::Z, py::arg("q"), "Apply a Z gate to qubit q.")
            .def("y", &InverseSim::Y, py::arg("q"), "Apply a Y gate to qubit q.")
            .def("cx", &InverseSim::Cx, py::arg("control"), py::arg("target"),
                 "Apply a CX gate from control to target.")
            .def("cz", &InverseSim::Cz, py::arg("control"), py::arg("target"),
                 "Apply a CZ gate from control to target.")
            .def("cy", &InverseSim::Cy, py::arg("control"), py::arg("target"),
                 "Apply a CY gate from control to target.")
            .def("measure_x", &InverseSim::MeasureX, py::arg("q"),
                 "Measure qubit q in Hadamard basis.")
            .def("measure_z", &InverseSim::MeasureZ, py::arg("q"),
                 "Measure qubit q in computational basis.")
            .def("measure_and_discard_x", &InverseSim::MeasureAndDiscardX, py::arg("q"),
                 "Measure qubit q in the X basis, discard it, and return the boolean outcome.")
            .def("measure_and_discard_z", &InverseSim::MeasureAndDiscardZ, py::arg("q"),
                 "Measure qubit q in the Z basis, discard it, and return the boolean outcome.")
            .def("is_deterministic_measure_x", &InverseSim::IsDeterministicMeasureX, py::arg("q"),
                 "Return whether an X measurement is deterministic.")
            .def("is_deterministic_measure_z", &InverseSim::IsDeterministicMeasureZ, py::arg("q"),
                 "Return whether a Z measurement is deterministic.")
            .def("postselect_x", &InverseSim::PostselectX, py::arg("q"), py::arg("outcome"),
                 "Postselect on the outcome of a nondeterministic X measurement.")
            .def("postselect_z", &InverseSim::PostselectZ, py::arg("q"), py::arg("outcome"),
                 "Postselect on the outcome of a nondeterministic Z measurement.")
            .def("print", &InverseSim::Print, "Print the backend's tableau to stdout.")
            .def(
                "__repr__",
                [](const InverseSim& sim) {
                    auto output = py::module_::import("io").attr("StringIO")();
                    {
                        py::scoped_ostream_redirect redirect(std::cout, output);
                        sim.Print();
                    }
                    return output.attr("getvalue")().cast<std::string>();
                },
                "Print the backend's tableau to stdout")
            .def("memory_usage", &InverseSim::MemoryUsage,
                 "Return the simulator's memory usage in bytes.");

    m.def(
        "Simulator",
        [](stabaal::QubitSize num_qubits, int compression_level) {
            return InverseSim(num_qubits, compression_level);
        },
        py::arg("num_qubits"), py::arg("compression_level") = 0, constructor_doc);

    m.def(
        "Simulator",
        [](stabaal::QubitSize num_qubits, const py::object& backend, int compression_level) {
            if (compression_level == 0) return backend(num_qubits);
            return backend(num_qubits, py::arg("compression_level") = compression_level);
        },
        py::arg("num_qubits"), py::arg_v("backend", inverse, "InverseTableau"),
        py::arg("compression_level") = 0,
        "Create a simulator using the selected backend. Only nonzero compression levels "
        "are passed to its constructor.");
}
