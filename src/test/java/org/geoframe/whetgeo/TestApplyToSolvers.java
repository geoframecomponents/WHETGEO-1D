package org.geoframe.whetgeo;

import java.io.File;
import java.lang.reflect.Field;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.geoframe.whetgeo1d.io.Whetgeo1DInputsBuilder;
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler;
import org.geoframe.whetgeo1d.solvers.HeatAdvectionDiffusionSolver1D;
import org.geoframe.whetgeo1d.solvers.HeatAdvectionDiffusionSolverWithSurfaceEnergyBalance1D;
import org.geoframe.whetgeo1d.solvers.HeatDiffusionSolver1D;
import org.geoframe.whetgeo1d.solvers.HeatDiffusionSolverWithFreezingThawing1D;
import org.geoframe.whetgeo1d.solvers.HeatDiffusionSolverWithFreezingThawingWithSurfaceEnergyBalance1D;
import org.geoframe.whetgeo1d.solvers.HeatDiffusionSolverWithSurfaceEnergyBalance1D;
import org.geoframe.whetgeo1d.solvers.RichardsConservativeSoluteADESolver1D;
import org.geoframe.whetgeo1d.solvers.RichardsConservativeSoluteADESolverWithRootWaterUptake1D;
import org.geoframe.whetgeo1d.solvers.RichardsSolver1D;
import org.geoframe.whetgeo1d.solvers.RichardsSolverWithRootWaterUptake1D;
import org.hortonmachine.dbs.compat.ADb;
import org.hortonmachine.dbs.compat.EDb;

/**
 * {@link Whetgeo1DInputsHandler#applyTo(Object)} must set, on every WHETGEO-1D
 * solver, each input field the solver has, and its field table must not name
 * fields no solver has (a typo there would silently skip a field).
 *
 * @author Andrea Antonello (https://g-ant.eu)
 */
public class TestApplyToSolvers extends WGTestCase {

	private static final List<Class<?>> SOLVERS = List.of(HeatAdvectionDiffusionSolver1D.class,
			HeatAdvectionDiffusionSolverWithSurfaceEnergyBalance1D.class, HeatDiffusionSolver1D.class,
			HeatDiffusionSolverWithFreezingThawing1D.class,
			HeatDiffusionSolverWithFreezingThawingWithSurfaceEnergyBalance1D.class,
			HeatDiffusionSolverWithSurfaceEnergyBalance1D.class, RichardsConservativeSoluteADESolver1D.class,
			RichardsConservativeSoluteADESolverWithRootWaterUptake1D.class, RichardsSolver1D.class,
			RichardsSolverWithRootWaterUptake1D.class);

	public void testEveryInputFieldOfEverySolverIsSet() throws Exception {
		try (var inputs = new Whetgeo1DInputsHandler(buildInputsWithEveryColumn())) {
			inputs.read();
			List<String> applicable = Whetgeo1DInputsHandler.applicableSolverFields();

			for (Class<?> solverClass : SOLVERS) {
				Object solver = solverClass.getDeclaredConstructor().newInstance();
				List<String> set = inputs.applyTo(solver);
				for (String name : applicable) {
					if (hasField(solverClass, name)) {
						assertTrue(solverClass.getSimpleName() + "." + name + " was not set", set.contains(name));
						assertNotNull(solverClass.getSimpleName() + "." + name + " is null",
								solverClass.getField(name).get(solver));
					}
				}
			}

			// spot checks: the same arrays the handler holds, under the solver's names
			HeatDiffusionSolver1D heat = new HeatDiffusionSolver1D();
			inputs.applyTo(heat);
			assertSame(inputs.spaceDelta, heat.spaceDeltaZ);
			assertSame(inputs.psi, heat.psiIC);
			assertSame(inputs.temperatureIC, heat.temperature);
			assertSame(inputs.soilParticlesThermalConductivity, heat.thermalConductivitySoilParticles);
			assertSame(inputs.alphaSS, heat.alphaSpecificStorage);

			RichardsConservativeSoluteADESolver1D solute = new RichardsConservativeSoluteADESolver1D();
			inputs.applyTo(solute);
			assertSame(inputs.temperatureIC, solute.temperatureIC);

			RichardsSolverWithRootWaterUptake1D rootUptake = new RichardsSolverWithRootWaterUptake1D();
			List<String> set = inputs.applyTo(rootUptake);
			assertSame(inputs.thetaWP, rootUptake.thetaWP);
			assertSame(inputs.thetaFC, rootUptake.thetaFC);
			assertFalse("a Richards solver has no soil particles density", set.contains("soilParticlesDensity"));
		}
	}

	public void testEveryMappedNameExistsInSomeSolver() throws Exception {
		for (String name : Whetgeo1DInputsHandler.applicableSolverFields()) {
			boolean found = SOLVERS.stream().anyMatch(c -> hasField(c, name));
			assertTrue("no solver has a field named " + name, found);
		}
	}

	public void testFieldsNotInTheInputsAreLeftAlone() throws Exception {
		// a database without thetaWP/thetaFC: the solver keeps what it had
		String path = getTmpPath("ApplyToPartial", ".gpkg");
		new File(path).delete();
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(path);
			new Whetgeo1DInputsBuilder(db).layer(0.0, 10, 0, 1).domainBottom(-1.0)
					.initialCondition(0.0, -1.0, 273.15).initialCondition(-1.0, 0.0, 273.15)
					.parameterSet(Map.of("thetaS", 0.4, "thetaR", 0.05, "n", 1.5, "alpha", 1.0, "Ks", 1e-5))
					.vanGenuchtenSlots().write();
		}
		try (var inputs = new Whetgeo1DInputsHandler(path)) {
			inputs.read();
			RichardsSolverWithRootWaterUptake1D solver = new RichardsSolverWithRootWaterUptake1D();
			double[] own = { 0.1 };
			solver.thetaWP = own;
			List<String> set = inputs.applyTo(solver);
			assertFalse(set.contains("thetaWP"));
			assertSame(own, solver.thetaWP);
			assertSame(inputs.thetaS, solver.thetaS);
		}
	}

	private static boolean hasField(Class<?> type, String name) {
		try {
			Field field = type.getField(name);
			return field != null;
		} catch (NoSuchFieldException e) {
			return false;
		}
	}

	/** A small column whose parameter table has every column the input handler knows. */
	private String buildInputsWithEveryColumn() throws Exception {
		String path = getTmpPath("ApplyToEveryColumn", ".gpkg");
		new File(path).delete();
		Map<String, Object> set = new LinkedHashMap<>();
		set.put("spDensity", 2500.0);
		set.put("spConductivity", 2.5);
		set.put("spSpecificHeatCapacity", 1000.0);
		set.put("thetaS", 0.4);
		set.put("thetaR", 0.05);
		set.put("thetaWP", 0.1);
		set.put("thetaFC", 0.3);
		set.put("meltingT", 273.15);
		set.put("n", 1.5);
		set.put("alpha", 1.0);
		set.put("alphaSpecificStorage", 0.0);
		set.put("betaSpecificStorage", 0.0);
		set.put("Ks", 1e-5);
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(path);
			new Whetgeo1DInputsBuilder(db).layer(0.0, 10, 0, 1).domainBottom(-1.0)
					.initialCondition(0.0, -1.0, 273.15).initialCondition(-1.0, 0.0, 273.15).parameterSet(set)
					.vanGenuchtenSlots().write();
		}
		return path;
	}
}
