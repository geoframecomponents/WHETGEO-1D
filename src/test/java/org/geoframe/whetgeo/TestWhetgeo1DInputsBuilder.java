package org.geoframe.whetgeo;

import static org.geoframe.whetgeo1d.io.Whetgeo1DInputsHandler.*;

import java.io.File;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.geoframe.whetgeo1d.io.Whetgeo1DInputsBuilder;
import org.hortonmachine.dbs.compat.ADb;
import org.hortonmachine.dbs.compat.EDb;
import org.hortonmachine.dbs.compat.IHMResultSetMetaData;
import org.hortonmachine.dbs.utils.SqlName;
import org.hortonmachine.dbs.utils.TableName;

/**
 * {@link Whetgeo1DInputsBuilder} must write exactly the tables the committed
 * input fixtures hold: each test rebuilds one fixture with the builder and
 * compares every table, row by row.
 *
 * @author Andrea Antonello (https://g-ant.eu)
 */
public class TestWhetgeo1DInputsBuilder extends WGTestCase {

	public void testRebuildsHeatDiffusionFixture() throws Exception {
		String fixture = getRes("/input/gpkg/HeatDiffusionSteadyStateTwoDirichlet.gpkg");
		String built = newGpkgPath("HeatDiffusionBuilt");

		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(built);
			Whetgeo1DInputsBuilder builder = new Whetgeo1DInputsBuilder(db)//
					.layer(0.0, 50, 0, 1)//
					.domainBottom(-1.0)//
					.initialCondition(0.0, 0.0, 285.15)//
					.initialCondition(-1.0, 0.0, 285.15)//
					.parameterSet(params("spDensity", 2500, "spConductivity", 2.5, "spSpecificHeatCapacity", 1000,
							"thetaS", 0.38, "thetaR", 0.068, "meltingT", 273.15, "alpha", 0.8, "n", 1.09,
							"alphaSpecificStorage", 0.0, "betaSpecificStorage", 0.0))//
					.vanGenuchtenSlots();
			// the fixture maps the names of every retention model, not only Van Genuchten's
			String[][] otherNames = { { "psiD", "par2" }, { "psiMedian", "par1" }, { "sigma", "par2" },
					{ "w", "par1" }, { "sigma1", "par2" }, { "sigma2", "par3" }, { "h1", "par4" },
					{ "h2", "par5" } };
			for (String[] name : otherNames) {
				builder.parameterSlot(name[0], name[1]);
			}
			builder.constantTimeseries(TABLE_TEMPERATURE_TOP_INTERFACE, "2000-01-01 00:00", "2000-03-01 00:00", 60,
					20.0)//
					.constantTimeseries(TABLE_TEMPERATURE_BOTTOM_INTERFACE, "2000-01-01 00:00", "2000-03-01 00:00", 60,
							5.0)//
					.write();
		}

		assertSameTables(fixture, built);
	}

	public void testRebuildsCoupledRichardsFixtureWithPondAndRealRain() throws Exception {
		String fixture = getRes("/input/gpkg/RichardsCoupled_VG.gpkg");
		String built = newGpkgPath("RichardsCoupledBuilt");

		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(built);
			new Whetgeo1DInputsBuilder(db)//
					.layer(0.0, 50, 1, 1)//
					.layer(-1.0, 50, 1, 2)//
					.layer(-2.0, 50, 1, 3)//
					.domainBottom(-3.0)//
					.pseudoCell(0, 1, 1.0, "Surface ponding reservoir coupled via TOP_COUPLED")//
					.initialCondition(0.0, -3.0, 273.15)//
					.initialCondition(-3.0, 0.0, 273.15)//
					.parameterSet(vanGenuchten(0.36689, 0.05385, 2.991, 2.54723, 5.40583e-05))//
					.parameterSet(vanGenuchten(0.46291, 0.06707, 0.445, 1.65275, 5.18521e-06))//
					.parameterSet(vanGenuchten(0.48664, 0.13335, 0.846, 1.34174, 9.73284e-07))//
					.vanGenuchtenSlots()//
					.timeseriesFromCsv("timeseries_topBC", getRes("/input/TimeSeries/precip.csv"))//
					.timeseriesFromCsv("timeseries_bottomBC", getRes("/input/TimeSeries/bottom.csv"))//
					.write();
		}

		assertSameTables(fixture, built);
	}

	public void testLayersCanBeGivenInAnyOrder() throws Exception {
		String inOrder = newGpkgPath("InOrder");
		String shuffled = newGpkgPath("Shuffled");
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(inOrder);
			new Whetgeo1DInputsBuilder(db).layer(0.0, 10, 0, 1).layer(-1.0, 20, 0, 1).domainBottom(-3.0).write();
		}
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(shuffled);
			new Whetgeo1DInputsBuilder(db).domainBottom(-3.0).layer(-1.0, 20, 0, 1).layer(0.0, 10, 0, 1).write();
		}
		assertSameTables(inOrder, shuffled);
	}

	public void testRejectsBadInput() throws Exception {
		try (ADb db = EDb.GEOPACKAGE.getDb()) {
			db.open(newGpkgPath("Bad"));

			assertRejected("grid without bottom",
					() -> new Whetgeo1DInputsBuilder(db).layer(0.0, 10, 0, 1).write());
			assertRejected("layer without cells", () -> new Whetgeo1DInputsBuilder(db).layer(0.0, 0, 0, 1));
			assertRejected("parameterID without parameter set",
					() -> new Whetgeo1DInputsBuilder(db).layer(0.0, 10, 0, 2).domainBottom(-1.0)
							.parameterSet(vanGenuchten(0.4, 0.05, 1.0, 1.5, 1e-5)).write());
			assertRejected("parameter sets with different names",
					() -> new Whetgeo1DInputsBuilder(db).parameterSet(params("thetaS", 0.4))
							.parameterSet(params("thetaR", 0.05)));
			assertRejected("single initial condition point",
					() -> new Whetgeo1DInputsBuilder(db).initialCondition(0.0, 0.0, 273.15).write());
			assertRejected("times and values of different length",
					() -> new Whetgeo1DInputsBuilder(db).timeseries("timeseries_x", new long[] { 1, 2 },
							new double[] { 1 }));
			assertRejected("same timeseries twice", () -> new Whetgeo1DInputsBuilder(db)
					.constantTimeseries("timeseries_x", "2000-01-01 00:00", "2000-01-01 02:00", 60, 1.0)
					.constantTimeseries("timeseries_x", "2000-01-01 00:00", "2000-01-01 02:00", 60, 1.0));

			// nothing was written by the rejected builders, so a good one still works...
			new Whetgeo1DInputsBuilder(db)
					.constantTimeseries("timeseries_x", "2000-01-01 00:00", "2000-01-01 02:00", 60, 1.0).write();
			assertEquals(3, db.getCount(SqlName.m("timeseries_x")));
			// ...but not twice into the same table
			assertRejected("table that already holds data", () -> new Whetgeo1DInputsBuilder(db)
					.constantTimeseries("timeseries_x", "2000-01-01 00:00", "2000-01-01 02:00", 60, 1.0).write());
		}
	}

	private interface Action {
		void run() throws Exception;
	}

	private static void assertRejected(String what, Action action) {
		try {
			action.run();
			fail("should have been rejected: " + what);
		} catch (IllegalArgumentException | IllegalStateException e) {
			// expected
		} catch (Exception e) {
			fail("unexpected error for " + what + ": " + e);
		}
	}

	private static Map<String, Object> vanGenuchten(double thetaS, double thetaR, double alpha, double n, double ks) {
		return params("thetaS", thetaS, "thetaR", thetaR, "alpha", alpha, "n", n, "alphaSpecificStorage", 0.0,
				"betaSpecificStorage", 0.0, "Ks", ks);
	}

	private static Map<String, Object> params(Object... namesAndValues) {
		Map<String, Object> map = new LinkedHashMap<>();
		for (int i = 0; i < namesAndValues.length; i += 2) {
			map.put((String) namesAndValues[i], namesAndValues[i + 1]);
		}
		return map;
	}

	private String newGpkgPath(String prefix) throws Exception {
		String path = getTmpPath(prefix, ".gpkg");
		new File(path).delete();
		return path;
	}

	/** Every non-gpkg table of {@code expectedPath} must exist in {@code actualPath} with the same rows. */
	private static void assertSameTables(String expectedPath, String actualPath) throws Exception {
		try (ADb expected = EDb.GEOPACKAGE.getDb(); ADb actual = EDb.GEOPACKAGE.getDb()) {
			expected.open(expectedPath);
			actual.open(actualPath);
			List<String> expectedTables = userTables(expected);
			assertEquals(expectedTables, userTables(actual));
			for (String table : expectedTables) {
				assertEquals("columns of " + table, columns(expected, table), columns(actual, table));
				List<Object[]> expectedRows = rows(expected, table);
				List<Object[]> actualRows = rows(actual, table);
				assertEquals("row count of " + table, expectedRows.size(), actualRows.size());
				for (int i = 0; i < expectedRows.size(); i++) {
					Object[] expectedRow = expectedRows.get(i);
					Object[] actualRow = actualRows.get(i);
					for (int c = 0; c < expectedRow.length; c++) {
						String where = table + " row " + i + " column " + (c + 1);
						if (expectedRow[c] instanceof Number e && actualRow[c] instanceof Number a) {
							// some fixtures went through a float conversion, ex. 0.46291000000000004
							double tolerance = 1e-12 * Math.max(1.0, Math.abs(e.doubleValue()));
							assertEquals(where, e.doubleValue(), a.doubleValue(), tolerance);
						} else {
							assertEquals(where, expectedRow[c], actualRow[c]);
						}
					}
				}
			}
		}
	}

	private static List<String> userTables(ADb db) throws Exception {
		List<String> tables = new ArrayList<>();
		for (TableName tableName : db.getTables()) {
			String table = tableName.getName();
			if (!table.startsWith("gpkg_") && !table.startsWith("rtree_") && !table.startsWith("sqlite_")) {
				tables.add(table);
			}
		}
		tables.sort(String::compareTo);
		return tables;
	}

	private static List<String> columns(ADb db, String table) throws Exception {
		List<String> columns = new ArrayList<>();
		for (String[] column : db.getTableColumns(SqlName.m(table))) {
			columns.add(column[0] + " " + column[1] + " " + column[2]);
		}
		return columns;
	}

	private static List<Object[]> rows(ADb db, String table) throws Exception {
		String sql = "SELECT * FROM " + SqlName.m(table).fixedDoubleName + " ORDER BY 1";
		return db.execOnResultSet(sql, rs -> {
			List<Object[]> rows = new ArrayList<>();
			IHMResultSetMetaData metaData = rs.getMetaData();
			int count = metaData.getColumnCount();
			while (rs.next()) {
				Object[] row = new Object[count];
				for (int i = 1; i <= count; i++) {
					row[i - 1] = rs.getObject(i);
				}
				rows.add(row);
			}
			return rows;
		});
	}
}
