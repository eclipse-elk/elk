/*******************************************************************************
 * Copyright (c) 2012, 2019 Kiel University and others.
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
package org.eclipse.elk.core.util.internal;

import java.util.List;

import org.eclipse.elk.core.data.LayoutMetaDataService;
import org.eclipse.elk.core.data.LayoutOptionData;
import org.eclipse.elk.graph.properties.IProperty;
import org.eclipse.elk.graph.properties.IPropertyHolder;
import org.eclipse.elk.graph.properties.IPropertyValueProxy;
import org.eclipse.elk.graph.properties.Property;

/**
 * A proxy class for lazy resolving of layout options.
 */
public final class LayoutOptionProxy implements IPropertyValueProxy {
    
    private enum Form {
        STORED, SCALAR, LIST
    }

    /** the serialized layout option value. */
    private final String value;
    private final Form form;
    
    /**
     * Create a layout option proxy for the given value.
     * 
     * @param value the serialized layout option value
     */
    public LayoutOptionProxy(final String value) {
        this(value, Form.STORED);
    }

    private LayoutOptionProxy(final String value, final Form form) {
        this.value = value;
        this.form = form;
    }

    /** Creates a proxy for a scalar literal from a graph language. */
    public static LayoutOptionProxy forScalar(final String value) {
        return new LayoutOptionProxy(value, Form.SCALAR);
    }

    /** Creates a proxy for a bracketed list literal from a graph language. */
    public static LayoutOptionProxy forList(final String value) {
        return new LayoutOptionProxy(value, Form.LIST);
    }

    /** Returns the serialized list literal for a list-valued property, or {@code null}. */
    public static LayoutOptionProxy listLiteral(final IProperty<?> property, final Object value) {
        if (value instanceof LayoutOptionProxy && ((LayoutOptionProxy) value).isList()) {
            return (LayoutOptionProxy) value;
        }
        LayoutOptionData option = getOptionData(property);
        if (option == null || option.getType() != LayoutOptionData.Type.LIST || !option.canParseValue()) {
            return null;
        }
        Object resolved = value instanceof IPropertyValueProxy
                ? ((IPropertyValueProxy) value).resolveValue(option) : value;
        return resolved instanceof List<?> ? forList(option.formatListValue((List<?>) resolved)) : null;
    }

    private static LayoutOptionData getOptionData(final IProperty<?> property) {
        if (property instanceof LayoutOptionData) {
            return (LayoutOptionData) property;
        }
        return property == null ? null : LayoutMetaDataService.getInstance().getOptionData(property.getId());
    }

    /** Returns whether the original literal was a list. */
    public boolean isList() {
        return form == Form.LIST;
    }
    
    /**
     * Create a layout option proxy with given key and value strings.
     * 
     * @param propertyHolder the property holder in which to store the new value
     * @param key the layout option identifier string
     * @param value the serialized value
     */
    public static void setProxyValue(final IPropertyHolder propertyHolder, final String key,
            final String value) {
        IProperty<LayoutOptionProxy> property = new Property<LayoutOptionProxy>(key);
        LayoutOptionProxy proxy = new LayoutOptionProxy(value);
        propertyHolder.setProperty(property, proxy);
    }
    
    @Override
    @SuppressWarnings("unchecked")
    public <T> T resolveValue(final IProperty<T> property) {
        LayoutOptionData option = getOptionData(property);
        if (option != null && (form == Form.STORED || isList() == (option.getType() == LayoutOptionData.Type.LIST))) {
            return (T) option.parseValue(value);
        }
        return null;
    }
    
    @Override
    public String toString() {
        return value;
    }
    
    @Override
    public boolean equals(final Object object) {
        if (object instanceof LayoutOptionProxy) {
            LayoutOptionProxy other = (LayoutOptionProxy) object;
            return form == other.form && (value == null ? other.value == null : value.equals(other.value));
        }
        return false;
    }
    
    @Override
    public int hashCode() {
        if (value != null) {
            return value.hashCode();
        }
        return 0;
    }

}
