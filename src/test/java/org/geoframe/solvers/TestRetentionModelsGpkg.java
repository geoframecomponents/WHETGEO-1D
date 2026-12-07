/*
 * GNU GPL v3 License
 *
 * Copyright 2026 Andrea Antonello
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
package org.geoframe.solvers;

import java.io.File;
import java.util.Date;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.function.Consumer;

import org.geoframe.whetgeo1d.core.equationstate.EquationStateFactory.StateEquationModel;
import org.geoframe.closureequation.conductivitymodel.ConductivityEquationFactory.CE_MODEL;
import org.geoframe.closureequation.interfaceconductivity.SimpleInterfaceConductivityFactory.SIC_TYPE;
import org.geoframe.closureequation.closureequation.SoilWaterRetentionCurveFactory.SWRC_MODEL;
import org.geoframe.closureequation.conductivitymodel.UnsaturatedHydraulicConductivityTemperatureFactory.UHC_TEMPERATURE_MODEL;
import org.geoframe.whetgeo.WGTestCase;
import org.geoframe.whetgeo1d.core.boundaryconditions.IBoundaryCondition.RichardsBoundaryConditionType;
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsBuilder;
import org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler;
import org.geoframe.whetgeo1d.solvers.RichardsSolver1D;
import org.hortonmachine.dbs.compat.ADb;
import org.hortonmachine.dbs.compat.EDb;
import org.hortonmachine.gears.io.geoframe.ReadNetCDFRichardsGrid1D;
import org.hortonmachine.gears.io.geoframe.ReadNetCDFRichardsOutput1D;
import org.hortonmachine.gears.utils.time.ETimeUtilities;

/**
 * Scenario: the same 3-layer column with a surface pond, driven by the same real
 * rainfall, with each of the four retention curve models (Van Genuchten,
 * Brooks-Corey, Kosugi, Romano). Inputs are written with
 * {@link Whetgeo1DInputsBuilder}, so each model's parameters reach the solver
 * through the {@code swrc_parameter_types} dictionary.
 *
 * <p>
 * The grids and parameters below are those of the matching
 * {@code /input/Grid_NetCDF/RichardsCoupled_*.nc} files of the old NetCDF based
 * {@code TestVanGenuchten}, {@code TestBrooksCorey}, {@code TestKosugi} and
 * {@code TestRomano}:
 * <ul>
 * <li>Van Genuchten and Brooks-Corey are run and compared, at every hourly step,
 * against the committed output of the original runs
 * ({@code /output/Check_RichardsCoupled_*.nc}).</li>
 * <li>Kosugi and Romano are not run: their committed outputs are no longer
 * reproduced by the current code even from the original NetCDF inputs (checked
 * 2026-10-21: max psi difference 4.9e-5 m for Kosugi and 1.6 m for Romano,
 * already at the first step), so they are no usable reference. For them the
 * test checks that the arrays read from the gpkg, all five retention curve slots
 * included, equal those of the original NetCDF grid.</li>
 * </ul>
 *
 * @author Andrea Antonello
 */
public class TestRetentionModelsGpkg extends WGTestCase {

	private static final double TOLERANCE = 1e-9;

	public void testVanGenuchten() throws Exception {
		double maxDiff = runAndCompare(SWRC_MODEL.VAN_GENUCHTEN, CE_MODEL.MUALEM_VAN_GENUCHTEN, "2015-12-15 00:00", 1e-11,
				b -> b.parameterSet(set(0.36689, 0.05385, 5.40583E-5, "n", 2.54723, "alpha", 2.991))
						.parameterSet(set(0.46291000000000004, 0.06707, 5.18521E-6, "n", 1.65275, "alpha", 0.445))
						.parameterSet(set(0.48663999999999996, 0.13335, 9.73284E-7, "n", 1.34174, "alpha", 0.846))
						.vanGenuchtenSlots(),
				"/output/Check_RichardsCoupled_VG.nc");
		assertTrue("Van Genuchten psi differs from the historical run by " + maxDiff, maxDiff < TOLERANCE);
	}

	public void testBrooksCorey() throws Exception {
		double maxDiff = runAndCompare(SWRC_MODEL.BROOKS_COREY, CE_MODEL.MUALEM_BROOKS_COREY, "2015-12-15 00:00", 1e-11,
				b -> b.parameterSet(set(0.36689, 0.05385, 5.40583E-5, "n", 2.54723, "psiD", -0.33399999999999996))
						.parameterSet(set(0.46291000000000004, 0.06707, 5.18521E-6, "n", 1.65275, "psiD", -2.247))
						.parameterSet(set(0.48663999999999996, 0.13335, 9.73284E-7, "n", 1.34174, "psiD",
								-1.3969999999999998))
						.brooksCoreySlots(),
				"/output/Check_RichardsCoupled_BC.nc");
		assertTrue("Brooks-Corey psi differs from the historical run by " + maxDiff, maxDiff < TOLERANCE);
	}

	public void testKosugiInputs() throws Exception {
		String inputsPath = buildColumn(
				b -> b.parameterSet(set(0.42, 0.09, 1.19444E-6, "psiMedian", -4.9, "sigma", 0.98))
						.parameterSet(set(0.41, 0.27, 8.3611E-6, "psiMedian", -2.63, "sigma", 1.79))
						.parameterSet(set(0.38, 0.01, 4.4444E-5, "psiMedian", -2.63, "sigma", 2.74))
						.kosugiSlots());
		assertInputsMatchGrid(inputsPath, "/input/Grid_NetCDF/RichardsCoupled_Kosugi.nc");
	}

	public void testRomanoInputs() throws Exception {
		String inputsPath = buildColumn(
				b -> b.parameterSet(set(0.39, 0.02, 9.81E-5, "w", 0.4, "sigma1", 0.2, "sigma2", 0.8, "h1", -10.25,
						"h2", -1.4))
						.parameterSet(set(0.2, 0.04, 9.81E-5, "w", 0.5, "sigma1", 0.4, "sigma2", 0.9, "h1", -1.25,
								"h2", -0.04))
						.parameterSet(set(0.5, 0.01, 6.0E-6, "w", 0.45, "sigma1", 0.3, "sigma2", 0.8, "h1", -2.3,
								"h2", -0.5))
						.romanoSlots());
		assertInputsMatchGrid(inputsPath, "/input/Grid_NetCDF/RichardsCoupled_Romano_new.nc");
	}

	/**
	 * The same column, with Van Genuchten and Brooks-Corey parameter sets side by side
	 * in one table: each set fills its slot from the column it has a value in.
	 */
	public void testMixedModelsInOneTable() throws Exception {
		Map<String, Object> vanGenuchten = set(0.36689, 0.05385, 5.40583E-5, "n", 2.54723, "alpha", 2.991);
		vanGenuchten.put("psiD", null);
		Map<String, Object> brooksCorey = set(0.46291, 0.06707, 5.18521E-6, "n", 1.65275, "alpha", null);
		brooksCorey.put("psiD", -2.247);
		String inputsPath = buildColumn(b -> b.parameterSet(vanGenuchten).parameterSet(brooksCorey)
				.parameterSet(vanGenuchten).vanGenuchtenSlots().parameterSlot("psiD", "par2"));
		try (var inputs = new Whetgeo1DInputsHandler(inputsPath)) {
			inputs.read();
			assertEquals(2.54723, inputs.par1SWRC[1]);
			assertEquals(2.991, inputs.par2SWRC[1]);
			assertEquals(1.65275, inputs.par1SWRC[2]);
			assertEquals(-2.247, inputs.par2SWRC[2]);
			assertEquals(Whetgeo1DInputsHandler.NODATA, inputs.par3SWRC[2]);
		}

		// a set with values in both alpha and psiD is ambiguous
		Map<String, Object> both = set(0.4, 0.05, 1e-5, "n", 1.5, "alpha", 1.0);
		both.put("psiD", -1.0);
		String ambiguousPath = buildColumn(b -> b.parameterSet(both).parameterSet(both).parameterSet(both)
				.vanGenuchtenSlots().parameterSlot("psiD", "par2"));
		try (var inputs = new Whetgeo1DInputsHandler(ambiguousPath)) {
			inputs.read();
			fail("a parameter set with values for two columns of the same slot must be rejected");
		} catch (IllegalArgumentException e) {
			assertTrue(e.getMessage(), e.getMessage().contains("par2"));
		}
	}

	/**
	 * Build the column with the given soil, run it and return the largest absolute
	 * difference of psi [m] from the historical run, over every cell and step.
	 */
	private double runAndCompare(SWRC_MODEL model, CE_MODEL conductivityModel, String endDate, double newtonTolerance,
			Consumer<Whetgeo1DInputsBuilder> soil, String checkFile) throws Exception {
		String startDate = "2015-01-15 00:00";
		String inputsPath = buildColumn(soil);

		ReadNetCDFRichardsOutput1D check = new ReadNetCDFRichardsOutput1D();
		check.richardsOutputFilename = getRes(checkFile);
		check.read();

		var inputs = new Whetgeo1DInputsHandler(inputsPath);
		inputs.read();

		RichardsSolver1D solver = new RichardsSolver1D();
		solver.z = inputs.z;
		solver.spaceDeltaZ = inputs.spaceDelta;
		solver.psiIC = inputs.psi;
		solver.temperature = inputs.temperatureIC;
		solver.controlVolume = inputs.controlVolume;
		solver.ks = inputs.Ks;
		solver.thetaS = inputs.thetaS;
		solver.thetaR = inputs.thetaR;
		solver.par1SWRC = inputs.par1SWRC;
		solver.par2SWRC = inputs.par2SWRC;
		solver.par3SWRC = inputs.par3SWRC;
		solver.par4SWRC = inputs.par4SWRC;
		solver.par5SWRC = inputs.par5SWRC;
		solver.alphaSpecificStorage = inputs.alphaSS;
		solver.betaSpecificStorage = inputs.betaSS;
		solver.inEquationStateID = inputs.equationStateID;
		solver.inParameterID = inputs.parameterID;
		solver.beta0 = -766.45;
		solver.referenceTemperatureSWRC = 278.15;
		solver.maxPonding = 0.0;
		solver.closureEquationModel = new SWRC_MODEL[] { SWRC_MODEL.WATER_DEPTH, model };
		solver.equationStateModel = new StateEquationModel[] { StateEquationModel.WATER_DEPTH, StateEquationModel.valueOf(model.name()) };
		solver.hydraulicConductivityModel = new CE_MODEL[] { null, conductivityModel };
		solver.hydraulicConductivityTemperatureModel = UHC_TEMPERATURE_MODEL.NOTEMPERATURE;
		solver.interfaceHydraulicConductivityType = SIC_TYPE.MAX;
		solver.topBCType = RichardsBoundaryConditionType.TOP_COUPLED;
		solver.bottomBCType = RichardsBoundaryConditionType.BOTTOM_FREE_DRAINAGE;
		solver.delta = 0;
		solver.tTimeStep = 3600;
		solver.timeDelta = 1800;
		solver.newtonTolerance = newtonTolerance;
		solver.nestedNewton = 1;
		solver.picardIteration = 1;
		solver.stationID = 0;

		double maxDiff = 0.0;
		int step = 0;
		try (inputs;
				var topBCIterator = inputs.iterateTimeseries("timeseries_topBC", startDate, endDate, 1000);
				var bottomBCIterator = inputs.iterateTimeseries("timeseries_bottomBC", startDate, endDate, 1000)) {
			while (topBCIterator.next() && bottomBCIterator.next()) {
				long timestamp = topBCIterator.timestamp();
				solver.inTopBC = new HashMap<>(Map.of(solver.stationID, topBCIterator.values()));
				solver.inBottomBC = new HashMap<>(Map.of(solver.stationID, bottomBCIterator.values()));
				solver.inCurrentDate = ETimeUtilities.INSTANCE.TIME_FORMATTER_UTC.format(new Date(timestamp));

				solver.solve();

				double[] expected = check.psi[step];
				assertEquals("cells at step " + step, expected.length, solver.outWaterSuctions.length);
				for (int k = 0; k < expected.length; k++) {
					maxDiff = Math.max(maxDiff, Math.abs(solver.outWaterSuctions[k] - expected[k]));
				}
				step++;
			}
		}
		assertEquals("number of steps", check.psi.length, step);
		return maxDiff;
	}

	/** The 3-layer column with the pond and the real rain, with the given soil, written to a new gpkg. */
	private String buildColumn(Consumer<Whetgeo1DInputsBuilder> soil) throws Exception {
		String inputsPath = getTmpPath("RetentionModel", ".gpkg");
		new File(inputsPath).delete();
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(inputsPath);
			Whetgeo1DInputsBuilder builder = new Whetgeo1DInputsBuilder(db)//
					.layer(0.0, 50, 1, 1)//
					.layer(-1.0, 50, 1, 2)//
					.layer(-2.0, 50, 1, 3)//
					.domainBottom(-3.0)//
					.pseudoCell(0, 1, 1.0, "Surface ponding reservoir coupled via TOP_COUPLED")//
					.initialCondition(0.0, -3.0, 273.15)//
					.initialCondition(-3.0, 0.0, 273.15)//
					.timeseriesFromCsv("timeseries_topBC", getRes("/input/TimeSeries/precip.csv"))//
					.timeseriesFromCsv("timeseries_bottomBC", getRes("/input/TimeSeries/bottom.csv"));
			soil.accept(builder);
			builder.write();
		}
		return inputsPath;
	}

	/** The arrays the solver gets from the gpkg must equal those of the original NetCDF grid. */
	private void assertInputsMatchGrid(String inputsPath, String gridFile) throws Exception {
		ReadNetCDFRichardsGrid1D grid = new ReadNetCDFRichardsGrid1D();
		grid.richardsGridFilename = getRes(gridFile);
		grid.read();
		try (var inputs = new Whetgeo1DInputsHandler(inputsPath)) {
			inputs.read();
			assertEquals(grid.KMAX, inputs.KMAX);
			assertArrayEquals("z", grid.z, inputs.z, 0, inputs.KMAX);
			assertArrayEquals("controlVolume", grid.controlVolume, inputs.controlVolume, 0, inputs.KMAX);
			// the last space delta is unused, the NetCDF grid stores -9999 there
			assertArrayEquals("spaceDelta", grid.spaceDelta, inputs.spaceDelta, 0, inputs.KMAX);
			assertArrayEquals("psiIC", grid.psiIC, inputs.psi, 0, inputs.KMAX);
			for (int i = 0; i < inputs.KMAX; i++) {
				assertEquals("equationStateID " + i, grid.equationStateID[i], inputs.equationStateID[i]);
				assertEquals("parameterID " + i, grid.parameterID[i], inputs.parameterID[i]);
			}
			// parameter arrays: index 0 is an unused dummy
			int sets = grid.thetaS.length;
			assertEquals(sets, inputs.thetaS.length);
			assertArrayEquals("thetaS", grid.thetaS, inputs.thetaS, 1, sets);
			assertArrayEquals("thetaR", grid.thetaR, inputs.thetaR, 1, sets);
			assertArrayEquals("Ks", grid.Ks, inputs.Ks, 1, sets);
			assertArrayEquals("par1", grid.par1SWRC, inputs.par1SWRC, 1, sets);
			assertArrayEquals("par2", grid.par2SWRC, inputs.par2SWRC, 1, sets);
			assertArrayEquals("par3", grid.par3SWRC, inputs.par3SWRC, 1, sets);
			assertArrayEquals("par4", grid.par4SWRC, inputs.par4SWRC, 1, sets);
			assertArrayEquals("par5", grid.par5SWRC, inputs.par5SWRC, 1, sets);
		}
	}

	private static void assertArrayEquals(String name, double[] expected, double[] actual, int from, int to) {
		for (int i = from; i < to; i++) {
			assertEquals(name + "[" + i + "]", expected[i], actual[i], 1e-12 * Math.max(1.0, Math.abs(expected[i])));
		}
	}

	/** One parameter set: thetaS, thetaR, Ks and the model's own named parameters. */
	private static Map<String, Object> set(double thetaS, double thetaR, double ks, Object... modelParameters) {
		Map<String, Object> set = new LinkedHashMap<>();
		set.put("thetaS", thetaS);
		set.put("thetaR", thetaR);
		for (int i = 0; i < modelParameters.length; i += 2) {
			set.put((String) modelParameters[i], modelParameters[i + 1]);
		}
		set.put("alphaSpecificStorage", 0.0);
		set.put("betaSpecificStorage", 0.0);
		set.put("Ks", ks);
		return set;
	}

}
