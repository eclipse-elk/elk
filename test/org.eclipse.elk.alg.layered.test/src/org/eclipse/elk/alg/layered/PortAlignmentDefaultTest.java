/*******************************************************************************
 * Copyright (c) 2026 Kiel University and others.
 *
 * This program and the accompanying materials are made available under the
 * terms of the Eclipse Public License 2.0 which is available at
 * http://www.eclipse.org/legal/epl-2.0.

 * This Source Code may also be made available under the following Secondary
 * Licenses when the conditions for such availability set forth in the Eclipse
 * Public License v. 2.0 are satisfied: GPL-3.0 which is available at
 * https://www.gnu.org/licenses/gpl-3.0-standalone.html.
 *
 * SPDX-License-Identifier: EPL-2.0 OR GPL-3.0-or-later
 *******************************************************************************/
package org.eclipse.elk.alg.layered;

import static org.junit.Assert.assertEquals;

import org.eclipse.elk.alg.layered.options.LayeredOptions;
import org.eclipse.elk.alg.test.PlainJavaInitialization;
import org.eclipse.elk.core.RecursiveGraphLayoutEngine;
import org.eclipse.elk.core.data.LayoutMetaDataService;
import org.eclipse.elk.core.options.CoreOptions;
import org.eclipse.elk.core.options.PortAlignment;
import org.eclipse.elk.core.util.NullElkProgressMonitor;
import org.eclipse.elk.graph.ElkNode;
import org.eclipse.elk.graph.util.ElkGraphUtil;
import org.junit.BeforeClass;
import org.junit.Test;

/**
 * Layered's declared default for {@code org.eclipse.elk.portAlignment.default} must be the alignment that a node
 * without the option is laid out with. Node sizing reads the option through {@link CoreOptions}, so a node that does
 * not set it gets the core default.
 *
 * <pre>
 * algorithm: layered
 * node m {
 *     layout [ size: 100, 80 ]
 *     port e1
 *     port e2
 * }
 * </pre>
 *
 * Layered puts both ports on the west side. Distributed, they are at y 53.33 and 26.67; justified, at y 80 and 0.
 */
public class PortAlignmentDefaultTest {

    private static final double TOLERANCE = 0.01;
    private static final double[] DISTRIBUTED_Y = { 160.0 / 3, 80.0 / 3 };

    @BeforeClass
    public static void init() {
        PlainJavaInitialization.initializePlainJavaLayout();
    }

    /** The default that layered declares, in its options class and in the registry, is the core default. */
    @Test
    public void testDeclaredDefaultIsCoreDefault() {
        PortAlignment coreDefault = CoreOptions.PORT_ALIGNMENT_DEFAULT.getDefault();

        assertEquals(PortAlignment.DISTRIBUTED, coreDefault);
        assertEquals(coreDefault, LayeredOptions.PORT_ALIGNMENT_DEFAULT.getDefault());
        assertEquals(coreDefault, declaredDefault());
    }

    /** A node without the option lays out like a node set to layered's declared default. */
    @Test
    public void testUnsetLaysOutAsDeclaredDefault() {
        double[] unset = portYs(null);

        assertEquals(DISTRIBUTED_Y[0], unset[0], TOLERANCE);
        assertEquals(DISTRIBUTED_Y[1], unset[1], TOLERANCE);

        double[] declared = portYs(declaredDefault());

        assertEquals(unset[0], declared[0], TOLERANCE);
        assertEquals(unset[1], declared[1], TOLERANCE);
    }

    private static PortAlignment declaredDefault() {
        return (PortAlignment) LayoutMetaDataService.getInstance()
                .getAlgorithmData(LayeredOptions.ALGORITHM_ID)
                .getDefaultValue(CoreOptions.PORT_ALIGNMENT_DEFAULT);
    }

    /** Lays out node {@code m}, with the given port alignment or without the option, and returns its ports' y. */
    private static double[] portYs(final PortAlignment alignment) {
        ElkNode graph = ElkGraphUtil.createGraph();
        graph.setProperty(CoreOptions.ALGORITHM, LayeredOptions.ALGORITHM_ID);
        ElkNode m = ElkGraphUtil.createNode(graph);
        m.setDimensions(100, 80);
        if (alignment != null) {
            m.setProperty(CoreOptions.PORT_ALIGNMENT_DEFAULT, alignment);
        }
        ElkGraphUtil.createPort(m);
        ElkGraphUtil.createPort(m);

        new RecursiveGraphLayoutEngine().layout(graph, new NullElkProgressMonitor());

        return new double[] { m.getPorts().get(0).getY(), m.getPorts().get(1).getY() };
    }
}
